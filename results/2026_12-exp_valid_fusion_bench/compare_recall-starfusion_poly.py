#!/usr/bin/env python3

import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--recall_starfusion", default="starfusion_recall.tsv")
parser.add_argument("--recall_poly", default="poly_recall.tsv")
parser.add_argument("--eval_fusions",default="fusions.tsv")
parser.add_argument("--output", default="recall-starfusion_v_poly-bar.png")
parser.add_argument("--random_seed", default=1, type=int, help="deterministic replicate sampling")
args = parser.parse_args()

CELL_LINES=['BT474', 'KPL4', 'MCF7', 'SKBR3']
N_REPLICATES=[1,5,10]
FRACTIONS=[x / 10 for x in range(1,11)]
# COLOR_RECALL='black'
# COLOR_OTHER='gray'
COLOR_STAR=['#08306b','#2171b5','#6baed6']
COLOR_POLY=['#7f2704','#d94801','#fd8d3c']
# median across seeds
# STARFUSION_RECALL='median'
# union across n sampled seeds
STARFUSION_RECALL='union'

def main():
    df_star = pd.read_csv(args.recall_starfusion,sep="\t")
    df_poly = pd.read_csv(args.recall_poly,sep="\t")
    df_eval = pd.read_csv(args.eval_fusions,sep="\t")
    counts = df_eval.value_counts("cell_line")
    
    # star
    recall_star=[]
    if STARFUSION_RECALL=='median':
        for key, df_group in df_star.groupby(['cell_line', 'downsample_fraction']):
            cell_line, fraction = key
            recall_med = df_group['recall'].median()
            recall_star.append((cell_line.upper(), fraction, recall_med))
        df_recall_star = pd.DataFrame(recall_star,columns=['cell_line', 'downsample_fraction', 'recall'])
    if STARFUSION_RECALL=='union':
        for n_replicates in N_REPLICATES:
            for key, df_group in df_star.groupby(['cell_line', 'downsample_fraction']):
                cell_line, fraction = key
                if fraction == 1.0:
                    recall = df_group.iloc[0,3]
                    recall_star.append((cell_line.upper(), fraction, recall, n_replicates))
                    continue
                df_sub=df_group.sample(n_replicates, random_state=args.random_seed)
                n_fusions_eval = df_eval[df_eval['cell_line']==cell_line.upper()]['fusion'].nunique()
                fusions_recalled = set()
                for i,row in df_sub.iterrows():
                    fusions = row['recalled_fusions']
                    for fusion in fusions.split(','):
                        fusions_recalled.add(fusion)
                recall = len(fusions_recalled) / n_fusions_eval
                recall_star.append((cell_line.upper(), fraction, recall, n_replicates))
        df_recall_star = pd.DataFrame(recall_star,columns=['cell_line', 'downsample_fraction', 'recall', 'n_replicates'])

    # poly
    recall_poly = []
    for n_replicates in N_REPLICATES:
        for key, df_group in df_poly.groupby(['cell_line', 'downsample_fraction']):
            cell_line, fraction = key
            if fraction == 1.0:
                recall = df_group.iloc[0,3]
                recall_poly.append((cell_line, fraction, recall, n_replicates))
                continue
            df_sub=df_group.sample(n_replicates, random_state=args.random_seed)
            n_fusions_eval = df_eval[df_eval['cell_line']==cell_line]['fusion'].nunique()
            fusions_recalled = set()
            for i,row in df_sub.iterrows():
                fusions = row['recalled_fusions']
                for fusion in fusions.split(','):
                    fusions_recalled.add(fusion)
            recall = len(fusions_recalled) / n_fusions_eval
            recall_poly.append((cell_line, fraction, recall, n_replicates))
    df_recall_poly = pd.DataFrame(recall_poly,columns=['cell_line', 'downsample_fraction', 'recall', 'n_replicates'])
    # # bar
    # fig,axs=plt.subplots(2,2,figsize=(9,5))
    # axs=axs.flatten()

    # width=0.02
    # offsets=[-1.5,-0.5,0.5,1.5]

    # for i,cell_line in enumerate(CELL_LINES):
    #     ax=axs[i]

    #     df_star_group=df_recall_star[
    #         df_recall_star['cell_line']==cell_line
    #     ].sort_values('downsample_fraction')

    #     ax.bar(
    #         df_star_group['downsample_fraction']+offsets[0]*width,
    #         df_star_group['recall'],
    #         width,
    #         color='black',
    #         label='STAR-Fusion (median)'
    #     )

    #     for j,n_replicates in enumerate(N_REPLICATES):
    #         df_poly_group=df_recall_poly[
    #             (df_recall_poly['cell_line']==cell_line) &
    #             (df_recall_poly['n_replicates']==n_replicates)
    #         ].groupby('downsample_fraction')['recall'].median().reset_index()

    #         df_poly_group=df_poly_group.sort_values('downsample_fraction')

    #         ax.bar(
    #             df_poly_group['downsample_fraction']+offsets[j+1]*width,
    #             df_poly_group['recall'],
    #             width,
    #             label=f'Poly (N={n_replicates})'
    #         )

    #     n_val=counts[cell_line.upper()]

    #     ax.set_title(f"{cell_line.upper()} (N={n_val})",loc='left')
    #     ax.set_xticks(FRACTIONS)
    #     ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)

    #     ax.spines['top'].set_visible(False)
    #     ax.spines['right'].set_visible(False)

    #     ax.set_ylim(0,1)
    #     ax.set_xlim(0.03,1.07)
    #     ax.set_ylabel('Recall')

    #     if i==0:
    #         handles,labels=ax.get_legend_handles_labels()
    #         fig.legend(handles,labels,loc='upper center',ncol=4,frameon=False)

    # fig.supxlabel('Downsample fraction')
    # fig.tight_layout(rect=[0,0,1,0.92])
    # fig.savefig(args.output,dpi=300)
    # bar
    fig,axs=plt.subplots(2,2,figsize=(9,5))
    axs=axs.flatten()

    if STARFUSION_RECALL=='median':
        width=0.02
        offsets=[-1.5,-0.5,0.5,1.5]
    else:
        width=0.015
        offsets=[-2.5,-1.5,-0.5,0.5,1.5,2.5]

    for i,cell_line in enumerate(CELL_LINES):
        ax=axs[i]

        df_star_group=df_recall_star[
            df_recall_star['cell_line']==cell_line
        ]

        if STARFUSION_RECALL=='median':
            df_star_group=df_star_group.sort_values('downsample_fraction')

            ax.bar(
                df_star_group['downsample_fraction']+offsets[0]*width,
                df_star_group['recall'],
                width,
                color='black',
                label='STAR-Fusion (median)'
            )
        else:
            for j,n_replicates in enumerate(N_REPLICATES):
                df_star_sub=df_star_group[
                    df_star_group['n_replicates']==n_replicates
                ].sort_values('downsample_fraction')

                ax.bar(
                    df_star_sub['downsample_fraction']+offsets[j]*width,
                    df_star_sub['recall'],
                    width,
                    color=COLOR_STAR[j],
                    label=f'STAR-Fusion (n={n_replicates})'
                )

        for j,n_replicates in enumerate(N_REPLICATES):
            df_poly_group=df_recall_poly[
                (df_recall_poly['cell_line']==cell_line) &
                (df_recall_poly['n_replicates']==n_replicates)
            ].groupby('downsample_fraction')['recall'].median().reset_index()

            df_poly_group=df_poly_group.sort_values('downsample_fraction')

            offset = offsets[j+1] if STARFUSION_RECALL=='median' else offsets[j+3]

            ax.bar(
                df_poly_group['downsample_fraction']+offset*width,
                df_poly_group['recall'],
                width,
                color=COLOR_POLY[j],
                label=f'Poly (n={n_replicates})'
            )

        n_val=counts[cell_line.upper()]

        ax.set_title(f"{cell_line.upper()} (N={n_val})",loc='left')
        ax.set_xticks(FRACTIONS)
        ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        ax.set_ylim(0,1)
        ax.set_xlim(0.03,1.07)
        ax.set_ylabel('Recall')

        if i==0:
            handles,labels=ax.get_legend_handles_labels()
            fig.legend(handles,labels,loc='upper center',ncol=6 if STARFUSION_RECALL=='union' else 4,frameon=False, fontsize=8)

    fig.supxlabel('Downsample fraction')
    fig.tight_layout(rect=[0,0,1,0.92])
    fig.savefig(args.output,dpi=300)
            


if __name__=="__main__":
    main()
