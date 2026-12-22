#!/usr/bin/env python3

import argparse
import os
import shutil

parser=argparse.ArgumentParser()
parser.add_argument("--input", default="chimeric_beds_sort")
parser.add_argument("--output_suffix", default="-breast-tumor-rna-bed")
args = parser.parse_args()

CELL_LINES = {'bt474', 'kpl4', 'mcf7', 'skbr3'}

def main():
    for cell_line in CELL_LINES:
        os.makedirs(cell_line + args.output_suffix,exist_ok=True)
    files = os.listdir(args.input)
    for f in files:
        s = f.split('-')[0]
        cell_line = s.split('_')[1]
        outdir = cell_line + args.output_suffix
        shutil.copy(
            os.path.join(args.input, f),
            os.path.join(outdir, f)
        )



if __name__ == "__main__":
    main()
