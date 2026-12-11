#!/usr/bin/env python3

import argparse
import multiprocessing as mp
import os
from polymerization.star import chimeric2bedpe

parser=argparse.ArgumentParser()
parser.add_argument("--starfusion_outdir_prefix", default="star_fusion-")
parser.add_argument("--starfusion_chimeric", default="Chimeric.out.junction")
parser.add_argument("--outdir", default="chimeric_beds")
parser.add_argument("--cpus", default=10, type=int)
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[x/10 for x in range(1,11)]
SEEDS=list(range(1,11))

def get_chimeric_file(cell_line, fraction, seed):
    f = os.path.join(
        cell_line,
        f"{args.starfusion_outdir_prefix}f_{fraction}-seed{seed}",
        args.starfusion_chimeric
    )
    assert os.path.exists(f)
    return f
def main():
    os.makedirs(args.outdir,exist_ok=True)
    for cell_line in CELL_LINES:
        # full reads
        fraction=1.0
        seed=0
        chimeric_file = get_chimeric_file(cell_line, fraction, seed)
        out_file = os.path.join(
            args.outdir,
            f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
        )
        chimeric2bedpe(chimeric_file, out_file, has_header=True, bgzip=True)
        queries = []
        for seed in SEEDS:
            for fraction in fractions:
                chimeric_file = get_chimeric_file(cell_line, fraction, seed)
                out_file = os.path.join(
                    args.outdir,
                    f"cell_{cell_line}-f_{fraction}-seed_{seed}.bed.gz"
                )
                queries.append(
                    (
                    chimeric_file, out_file, True, True
                    )
                )
        with mp.Pool(args.cpus) as p:
            results = p.starmap(chimeric2bedpe, queries)
        

if __name__=="__main__":
    main()

