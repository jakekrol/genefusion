#!/usr/bin/env python3

import argparse
import matplotlib.pyplot as plt
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--input", default="starfusion_recall.tsv")
parser.add_argument("--validation_fusions", default="fusions.tsv")
parser.add_argument("--output",default="starfusion_performance.png")
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[x / 10 for x in range(1,11)]

def main():
    df=pd.read_csv(args.input,sep="\t")

    ### count validation fusions per cell line
    df_val = pd.read_csv(args.validation_fusions,sep="\t")
    counts = df_val.value_counts("cell_line")

    ### plot
    fig,axs=plt.subplots(2,2,figsize=(9,5))
    axs=axs.flatten()
    width=0.035
    for i,cell_line in enumerate(CELL_LINES):
        ax=axs[i]
        ax_twin=ax.twinx()

        df_group=df[df['cell_line']==cell_line].sort_values('downsample_fraction')
        x=df_group['downsample_fraction']
        recall=df_group['recall']
        n_val = counts[cell_line.upper()]
        n_other=df_group['n_other_fusions']

        ax.bar(x-width/2,recall,width,color='black',label='Recall')
        ax_twin.bar(x+width/2,n_other,width,color='gray',label='Other fusions')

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
    fig.savefig(args.output,dpi=300)

if __name__ == "__main__":
    main()