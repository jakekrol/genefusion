#!/usr/bin/env python3

import pandas as pd

mapping = pd.read_csv('tx2gene.ctat.csv')
GENOME_LIB_DIR='/data/jake/FusionAnnotator/genome_lib_dir'

fa_ids = {
    line.split()[0][1:]
    for line in open(f'{GENOME_LIB_DIR}/ref_annot.cdna.fa')
    if line.startswith('>')
}

print('FASTA:', len(fa_ids))
print('Mapping:', len(mapping))
print('Overlap:', mapping.transcript_id.isin(fa_ids).sum())
print('FASTA missing from map:', len(fa_ids - set(mapping.transcript_id)))