#!/usr/bin/env python3


# to-do: plot distribution of results across seeds

import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--input", default="starfusion_recall.tsv")
parser.add_argument("--validation_fusions", default="fusions.tsv")
parser.add_argument("--output_box",default="starfusion_performance-box.png")
parser.add_argument("--output_bar",default="starfusion_performance-bar.png")
parser.add_argument("--fixed_seed", default=1, help='seed for bar plot')
# parser.add_argument("--variance", default=0.01, help="scatter horizontal gaussian variance")
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[x / 10 for x in range(1,11)]
COLOR_RECALL='black'
COLOR_OTHER='gray'

def main():
    df=pd.read_csv(args.input,sep="\t")

    ### count validation fusions per cell line
    df_val = pd.read_csv(args.validation_fusions,sep="\t")
    counts = df_val.value_counts("cell_line")


    ### plot
    ### plot
    fig,axs=plt.subplots(2,2,figsize=(9,5))
    axs=axs.flatten()
    shift = 0.025

    for i,cell_line in enumerate(CELL_LINES):
        ax_twin=axs[i].twinx()
        ax=axs[i]

        df_group=df[df['cell_line']==cell_line]
        n_val = counts[cell_line.upper()]

        for fraction, group in df_group.groupby('downsample_fraction'):
            x_recall = fraction - shift
            x_other = fraction + shift

            y_recall = group['recall'].dropna()
            y_other = group['n_other_fusions'].dropna()

            bp1 = ax.boxplot(
                y_recall,positions=[x_recall],widths=0.035,
                patch_artist=True,
                boxprops=dict(facecolor=COLOR_RECALL),
                showfliers=False
            )

            bp2 = ax_twin.boxplot(
                y_other,positions=[x_other],widths=0.035,
                patch_artist=True,
                boxprops=dict(facecolor=COLOR_OTHER),
                showfliers=False
            )

        # ax.set_xticks(FRACTIONS)
        # ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)
        ax.set_title(f"{cell_line.upper()} (n={n_val})",loc='left')

        ax.spines['top'].set_visible(False)
        ax_twin.spines['top'].set_visible(False)
        ax.spines['bottom'].set_visible(False)
        ax_twin.spines['bottom'].set_visible(False)

        ax.set_ylim(bottom=0,top=1)
        ax_twin.set_ylim(bottom=0)
        ax.set_xlim(0.03,1.07)
        ax.set_ylabel('Recall')
        ax_twin.set_ylabel('Num. other fusions')

        if i==0:
            fig.legend(
                [bp1['boxes'][0],bp2['boxes'][0]],
                ['Recall','Other fusions'],
                loc='upper center',ncol=2,frameon=False
            )
        # ax.set_xticks(FRACTIONS)
        # ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)
        # ax.tick_params(axis='x',bottom=True,labelbottom=True)

    for ax in axs:
        ax.set_xticks(FRACTIONS)
        ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)
        ax.tick_params(axis='x',bottom=True,labelbottom=True)

    fig.supxlabel('Downsample fraction')
    fig.tight_layout(rect=[0,0,1,0.92])
    fig.savefig(args.output_box,dpi=300)

    ### bar
    fig,axs=plt.subplots(2,2,figsize=(9,5))
    axs=axs.flatten()
    width=0.035
    for i,cell_line in enumerate(CELL_LINES):
        ax=axs[i]
        ax_twin=ax.twinx()
        # fixed seed
        # add the seed=0 downsample_fraction=1.0 case
        mask = (df['seed'] == 1) | (df['seed'] == 0)
        df_group = df[mask]
        df_group=df_group[df_group['cell_line']==cell_line].sort_values('downsample_fraction')
        x=df_group['downsample_fraction']
        recall=df_group['recall']
        n_val = counts[cell_line.upper()]
        n_other=df_group['n_other_fusions']

        ax.bar(x-width/2,recall,width,color='black',label='Recall (seed=0)')
        ax_twin.bar(x+width/2,n_other,width,color='gray',label='Other fusions (seed=0)')

        ax.set_title(f"{cell_line.upper()} (n={n_val})",loc='left')
        ax.set_xticks(FRACTIONS)
        ax.set_xticklabels([f'{x:.1f}' for x in FRACTIONS],fontsize=8)

        ax.spines['top'].set_visible(False)
        ax_twin.spines['top'].set_visible(False)

        ax.set_ylim(bottom=0,top=1)
        ax_twin.set_ylim(bottom=0)
        ax.set_xlim(0.03,1.07)
        ax.set_ylabel('Recall')
        ax_twin.set_ylabel('Num. other fusions')

        if i==0:
            handles1,labels1=ax.get_legend_handles_labels()
            handles2,labels2=ax_twin.get_legend_handles_labels()
            fig.legend(handles1+handles2,labels1+labels2,
                       loc='upper center',ncol=2,frameon=False)

    fig.supxlabel('Downsample fraction')
    fig.tight_layout(rect=[0,0,1,0.92])
    fig.savefig(args.output_bar,dpi=300)

if __name__ == "__main__":
    main()