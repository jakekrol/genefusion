#!/usr/bin/env python3

import argparse
import os
import subprocess
import sys
from polymerization.giggle2fusion import *
from polymerization.io import *
from polymerization.polymerization import *
import time

SHARDFILE="shardfile.tsv"
# BED="../2026_09-living_bed/grch37.genes.sort.bed"
BED="../2026_09-living_bed/ctat-grch37-genes.bed"
# DIR_OUT="g2f_out"
# DIR_AGG="g2f_agg"
# DIR_LOG="g2f_log"
DIR_OUT="g2f_out_ctat"
DIR_AGG="g2f_agg_ctat"
DIR_LOG="g2f_log_ctat"

MAX_WORKERS=30

for directory in [DIR_OUT, DIR_AGG, DIR_LOG]:
    os.makedirs(directory, exist_ok=True)

### read inputs
df_shard = read_giggle_shardfile(SHARDFILE)
df_bed = read_bed(BED, gene_col_idx=3)

steps=['giggle', 'clean', 'swap', 'intersect', 'evidence']
df_evidence = giggle2fusion(
    df_bed,
    df_shard,
    DIR_OUT,
    DIR_LOG,
    BED,
    max_workers=MAX_WORKERS,
    bgzip=True,
    verbose=True,
    steps=steps
)

agg_evidence_by_category(DIR_OUT,DIR_AGG, df_shard)