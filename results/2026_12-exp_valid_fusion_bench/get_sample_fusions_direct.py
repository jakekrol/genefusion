#!/usr/bin/env python3

# use chimeric files directly instead of giggle index

import argparse
from collections import Counter
import glob
import os
import pandas as pd
import shutil
import subprocess
import time

from polymerization.star import chimeric2bedpe

parser=argparse.ArgumentParser()
parser.add_argument("--bed", default="../2026_09-living_bed/ctat-grch37-genes.bed")
parser.add_argument("--bedtools", default="/data/jake/miniconda3/bin/bedtools")
# parser.add_argument("--starfusion_dir_prefix", default="star_fusion-")
# parser.add_argument("--chimeric_file_name", default="Chimeric.out.junction")
parser.add_argument("--dir_chimeric_beds", default="chimeric_beds_sort_uncln")
parser.add_argument("--cpus", default=30, type=int)
parser.add_argument("--outdir", default="sample_fusions_direct")
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[x/10 for x in range(1,10)]
SEEDS=list(range(1,11))

def validate_args():
    assert os.path.exists(args.bed)
    assert os.path.exists(args.bedtools)
    assert os.path.isdir(args.dir_chimeric_beds)
    assert args.cpus >=1

def run(cmd: str):
    print(f"# run: {cmd}")
    result = subprocess.run(cmd, shell=True)
    return result.returncode

def bedtools_intersect(bed_gene: str, bed_chimeric: str, bedtools: str, outfile: str, side: str):
    # 1-indexed
    if side == 'left':
        cols=['1','2','3','4']
    elif side == 'right':
        cols=['5','6','7','8']
    else:
        raise ValueError
    cmd = f"{bedtools} intersect -a {bed_gene} -b <(zcat {bed_chimeric} | cut -f {','.join(cols)}) -wb -wa > {outfile}"
    result = run(cmd)
    return result

def worker(bed_chimeric, outfile):
    pass

def worker(bed_chimeric, outfile):
    left = outfile + '.left'
    right = outfile + '.right'

    bedtools_intersect(args.bed, bed_chimeric, args.bedtools, left, 'left')
    bedtools_intersect(args.bed, bed_chimeric, args.bedtools, right, 'right')

    intersects2fusions(left, right, outfile)

    os.remove(left)
    os.remove(right)



def intersects2fusions(intersect_left, intersect_right, outfile):
    left = {}
    right = {}

    for path, result in [(intersect_left, left), (intersect_right, right)]:
        with open(path) as f:
            for line in f:
                fields = line.rstrip().split('\t')
                gene = fields[3]
                interval = tuple(fields[6:10])
                result.setdefault(interval, []).append(gene)

    counts = Counter()

    for interval in left.keys() & right.keys():
        for gene_left in left[interval]:
            for gene_right in right[interval]:
                counts[(gene_left, gene_right)] += 1

    with open(outfile, 'w') as out:
        for (gene_left, gene_right), count in sorted(counts.items(), key=lambda x: x[1], reverse=True):
            out.write(f'{gene_left}\t{gene_right}\t{count}\n')
    
def main():
    validate_args()
    files = os.listdir(args.dir_chimeric_beds)
    outfile='left.txt'
    side='left'
    bedtools_intersect(
        args.bed,
        os.path.join(args.dir_chimeric_beds,files[0]),
        args.bedtools,
        outfile,
        side
    )
    outfile='right.txt'
    side='right'
    bedtools_intersect(
        args.bed,
        os.path.join(args.dir_chimeric_beds,files[0]),
        args.bedtools,
        outfile,
        'right'
    )
    t_0=time.time()
    intersects2fusions('left.txt','right.txt','out.txt')
    t_e=time.time()
    print(f"# {t_e-t_0} seconds")



if __name__=="__main__":
    main()
