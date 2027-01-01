#!/usr/bin/env python3

import argparse
import glob
import os
from pathlib import Path
import pandas as pd
import shutil
import subprocess
from multiprocessing import Pool
from collections import defaultdict

parser=argparse.ArgumentParser()
# parser.add_argument("--outdir",default="pipeline_out",help="Pipeline out")
parser.add_argument("--outdir",default="pipeline_out_ctat",help="Pipeline out")
parser.add_argument("--dir_fastq", default="../2026_07-1kg-rna/output")
parser.add_argument("--fastq_suffix", default=".fastq.gz")
# parser.add_argument("--salmon_index",default="salmon_index",help="Salmon transcriptome index")
parser.add_argument("--salmon_index",default="salmon_index_ctat",help="Salmon transcriptome index")
# parser.add_argument("--transcript2gene", default="gencode.v19.transcript2gene.csv")
parser.add_argument("--transcript2gene", default="../2026_12-pyxtimport_gene_map-ctat/tx2gene.ctat.csv")
# parser.add_argument("--logfile",default="pipeline.log")
parser.add_argument("--logfile",default="pipeline.ctat.log")
# parser.add_argument("--output",default="pipeline-results.tsv")
parser.add_argument("--output",default="pipeline-results.ctat.tsv")
parser.add_argument("--cpus_parallel",type=int,default=5)
parser.add_argument("--cpus_per_run",type=int,default=4)
parser.add_argument("--cache",action="store_true")
args=parser.parse_args()
args.cpus_parallel=int(args.cpus_parallel)
args.cpus_per_run=int(args.cpus_per_run)

def run(cmd):
    print(f"# running cmd: {' '.join(map(str,cmd))}")
    return subprocess.run(cmd).returncode

def salmon_quant(fastq1,fastq2,outdir,threads):
    return run([
        "salmon","quant",
        "--index",args.salmon_index,
        "--libType","A",
        "--mates1",fastq1,
        "--mates2",fastq2,
        "--threads",str(threads),
        "--output",outdir
    ])

def clean_salmon(path,out):
    df = pd.read_csv(path,sep='\t')
    df['Name'] = df['Name'].str.replace(r'_\d+$', '', regex=True)
    df = df.groupby('Name', as_index=False).agg({
        'Length': 'first',
        'EffectiveLength': 'first',
        'TPM': 'sum',
        'NumReads': 'sum'
    })
    df.to_csv(out,sep='\t',index=False)

def pytximport_run(
    file_paths, transcript_gene_map, output_path,
    data_type='salmon', counts_from_abundance='length_scaled_tpm'
):
    return run([
        "pytximport", "run",
        "--file_paths", file_paths,
        "--data_type", data_type,
        "--transcript_gene_map", transcript_gene_map,
        "--counts_from_abundance", counts_from_abundance,
        "--output_path", output_path
    ])

def validate_args():
    assert os.path.isdir(args.salmon_index)
    assert os.path.isdir(args.dir_fastq)

def validate_executables():
    assert shutil.which("samtools")
    assert shutil.which("salmon")
    assert shutil.which("pytximport")
    assert shutil.which("bedtools")

def process_sample(row):
    sample = row['sample']
    fastq1=row['fastq1']
    fastq2=row['fastq2']
    outdir=os.path.join(args.outdir, sample)
    os.makedirs(outdir,exist_ok=True)
    salmon_out=os.path.join(outdir,f"salmon_out")
    pytximport_out=os.path.join(outdir,f"gene_expression.csv")

    # # salmon transcript expression
    errno=1
    if not (args.cache and os.path.exists(outdir)):
        result=salmon_quant(
            fastq1, fastq2, salmon_out, args.cpus_per_run
        )
        if result != 0:
            print(f"# salmon failed: {sample}")
            return sample, errno
    salmon_out_quant=os.path.join(salmon_out, "quant.sf")
    if not os.path.exists(salmon_out_quant):
        print(f"# salmon_out/quant.sf not found: {sample}")
        return sample,errno
    # clean
    salmon_out_quant_cln=salmon_out_quant.replace('quant.sf', 'quant.cln.sf')
    clean_salmon(
        salmon_out_quant,
        salmon_out_quant_cln
    )
    # transcript 2 gene expression
    errno=2
    if not (args.cache and os.path.exists()):
        result=pytximport_run(
            salmon_out_quant_cln, args.transcript2gene, pytximport_out
        )
        if result != 0:
            print(f"# pytximport run failed: {sample}")
            return sample,errno

    return sample,0


def main():
    validate_args()
    validate_executables()

    fastqs = glob.glob(f"{args.dir_fastq}/*{args.fastq_suffix}")
    queries=dict()
    for fastq in fastqs:
        sample = os.path.basename(fastq).split('_')[0]
        mate = os.path.basename(fastq).split('_')[1][0]
        if sample not in queries.keys():
            queries[sample] = {'r1': '', 'r2': ''}
        if mate == '1':
            queries[sample]['r1'] = fastq
        if mate == '2':
            queries[sample]['r2'] = fastq
    data = []
    for sample, sub_dict in queries.items():
        r1 = sub_dict['r1']
        r2 = sub_dict['r2']
        if r1 and r2:
            data.append((sample, r1, r2))
    df = pd.DataFrame(data, columns = ['sample', 'fastq1', 'fastq2'])

    rows=[row for _,row in df.iterrows()]

    # for i,row in df.iterrows():
    #     process_sample(row)
    #     breakpoint()

    with Pool(processes=args.cpus_parallel) as pool:
        results=pool.map(process_sample,rows)

    data = []
    for i,(sample,result) in enumerate(results):
        data.append((sample,result))
    df = pd.DataFrame(data,columns=['sample', 'result'])


if __name__ == "__main__":
    main()
