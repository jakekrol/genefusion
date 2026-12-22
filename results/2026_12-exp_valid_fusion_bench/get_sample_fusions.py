#!/usr/bin/env python3

import argparse
from polymerization.giggle2fusion import agg_intersect_by_sample

parser=argparse.ArgumentParser()
parser.add_argument("--dir_g2f", default="g2f_out")
parser.add_argument("--dir_out", default="sample_fusions")
parser.add_argument("--cpus", default=30, type=int)
args = parser.parse_args()

def main():
	agg_intersect_by_sample(args.dir_g2f, args.dir_out,cpus=args.cpus)

if __name__=="__main__":
    main()