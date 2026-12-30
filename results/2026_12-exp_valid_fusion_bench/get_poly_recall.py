#!/usr/bin/env python3

import argparse
import numpy as np
import os
import pandas as pd
from tqdm import tqdm

parser = argparse.ArgumentParser()
parser.add_argument("--eval_fusions", default="fusions.tsv")
parser.add_argument("--sample_fusions", default="sample_fusions")
parser.add_argument("--output", default="poly_recall.tsv")
parser.add_argument("--fusions_ignore", default="fusions_ignore.txt")
args = parser.parse_args()

def main():
	df_eval = pd.read_csv(args.eval_fusions,sep="\t")
	fusions_ignore=set()
	with open(args.fusions_ignore, 'r') as f:
		for line in f.readlines():
			fusions_ignore.add(line.strip())
	mask = ~df_eval['fusion'].isin(fusions_ignore)
	df_eval = df_eval[mask].reset_index(drop=True)
	df_eval['fusion_key'] = df_eval['fusion'].apply(lambda x: ''.join(sorted(x)))
	files = os.listdir(args.sample_fusions)
	data = []
	for f in tqdm(files, total=len(files)):
		try:
			cell_line = (f.split('-')[0].split('_')[1]).upper()
		except IndexError as e:
			print(e)
			continue
		# try:
		# 	cell_line = (f.split('-')[0].split('_')[1]).upper()
		# except IndexError as e:
		# 	print(e)
		# 	breakpoint()
		fraction = float(f.split('-')[1].split('_')[1])
		seed = int(f.split('-')[2].split('_')[1])
		f = os.path.join(args.sample_fusions, f)
		df = pd.read_csv(f, sep="\t", header=None)
		df.columns=['gene_left', 'gene_right', 'reads']
		df['fusion'] = df['gene_left'] + '--' + df['gene_right']
		df['fusion_key'] = df['fusion'].apply(lambda x: ''.join(sorted(x)))
		mask = df_eval['cell_line'] == cell_line
		df_tmp = df_eval[mask]
		df_merge = pd.merge(df_tmp, df, how='left', on = 'fusion_key')
		df_merge['reads'] = df_merge['reads'].fillna(0)
		fusions_recalled = list(df_merge[df_merge['reads']>0]['fusion_x'])
		m = df_eval[df_eval['cell_line']==cell_line]['fusion'].nunique()
		recall = len(fusions_recalled) / m
		data.append(
			(cell_line, fraction, seed, recall, ','.join(fusions_recalled))
		)
	df_out = pd.DataFrame(data)
	df_out.columns = ['cell_line', 'downsample_fraction', 'seed', 'recall', 'recalled_fusions']
	df_out.to_csv(args.output,sep="\t",index=False)

if __name__ == "__main__":
	main()