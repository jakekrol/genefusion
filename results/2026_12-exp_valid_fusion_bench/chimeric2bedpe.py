#!/usr/bin/env python3

import argparse
import multiprocessing as mp
import os
import tempfile
from polymerization.star import chimeric2bedpe
from polymerization.giggle2fusion import clean_excord

parser=argparse.ArgumentParser()
parser.add_argument("--starfusion_outdir_prefix", default="star_fusion-")
parser.add_argument("--starfusion_chimeric", default="Chimeric.out.junction")
parser.add_argument("--dir_out", default="chimeric_beds")
parser.add_argument("--dir_out_clean", default="chimeric_beds_cln")
parser.add_argument("--cpus", default=10, type=int)
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[x/10 for x in range(1,10)]
SEEDS=list(range(1,11))

def get_chimeric_file(cell_line, fraction, seed):
    f = os.path.join(
        cell_line,
        f"{args.starfusion_outdir_prefix}f_{fraction}-seed_{seed}",
        args.starfusion_chimeric
    )
    assert os.path.exists(f), f"file does not exist: {f}"
    return f

def worker(chimeric_file, bedpe, bedpe_cln):
    chimeric2bedpe(chimeric_file, bedpe, has_header=True, bgzip=True)
    clean_excord(bedpe, bedpe_cln, bgzip=True)
    return 0

def main():
    os.makedirs(args.dir_out,exist_ok=True)
    os.makedirs(args.dir_out_clean,exist_ok=True)
    for cell_line in CELL_LINES:
        # full reads
        fraction=1.0
        seed=0
        chimeric_file = get_chimeric_file(cell_line, fraction, seed)
        bedpe = os.path.join(
            args.dir_out,
            f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
        )
        bedpe_cln = os.path.join(
            args.dir_out_clean,
            f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
        )
        worker(chimeric_file, bedpe, bedpe_cln)
        # downsampled reads
        queries = []
        for seed in SEEDS:
            for fraction in FRACTIONS:
                chimeric_file = get_chimeric_file(cell_line, fraction, seed)
                bedpe = os.path.join(
                    args.dir_out,
                    f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
                )
                bedpe_cln = os.path.join(
                    args.dir_out_clean,
                    f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
                )
                queries.append(
                    (
                    chimeric_file, bedpe, bedpe_cln
                    )
                )
        with mp.Pool(args.cpus) as p:
            results = p.starmap(worker, queries)
        

if __name__=="__main__":
    main()

