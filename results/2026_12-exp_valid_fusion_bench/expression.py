#!/usr/bin/env python3

import argparse
import multiprocessing as mp
import os
import pandas as pd
import shutil
import subprocess

parser=argparse.ArgumentParser()
parser.add_argument("--transcript_gene_map", default="gencode.v19.transcript2gene.csv")
parser.add_argument("--salmon_index", default="salmon_index")
parser.add_argument("--output", default="expression.log")
parser.add_argument("--cpus_total", type=int, default=28)
parser.add_argument("--cpus_per_run", type = int, default = 4)
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
SEEDS=list(range(1,11))

def run(cmd: str):
    print(f"# running cmd: {cmd}")
    result = subprocess.run(cmd)
    return result.returncode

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

def worker(fq1, fq2, outdir_salmon, outfile_expression, threads, transcript_gene_map):
    result_salmon = salmon_quant(
        fq1, fq2, outdir_salmon, threads
    )
    if result_salmon == 0:
        result_pytximport = pytximport_run(
            os.path.join(outdir_salmon, "quant.sf"),
            transcript_gene_map,
            outfile_expression
        )
        return fq1, fq2, result_salmon, result_pytximport
    else:
        return fq1, fq2, 1, 1

def validate_args():
    assert os.path.isdir(args.salmon_index)
    assert os.path.exists(args.transcript_gene_map)

def validate_executables():
    assert shutil.which("salmon")
    assert shutil.which("pytximport")

def main():
    validate_executables()
    validate_args()
    processes = max(1, args.cpus_total // args.cpus_per_run)
    queries = []
    for cell_line in CELL_LINES:
        # full reads
        fq1 = os.path.join(cell_line, f"f_1.0-seed_0-r_1.fastq.gz")
        fq2 = os.path.join(cell_line, f"f_1.0-seed_0-r_2.fastq.gz")
        outdir_salmon = os.path.join(cell_line, f"salmon-f_1.0-seed_0")
        outfile_expr = os.path.join(cell_line, f"gene_expr-f_1.0-seed_0")
        queries.append((fq1, fq2, outdir_salmon, outfile_expr, args.cpus_per_run, args.transcript_gene_map))
        # downsampled
        for seed in SEEDS:
            for fraction in FRACTIONS:
                fq1 = os.path.join(cell_line, f"f_{fraction}-seed_{seed}-r_1.fastq.gz")
                fq2 = os.path.join(cell_line, f"f_{fraction}-seed_{seed}-r_2.fastq.gz")
                outdir_salmon = os.path.join(cell_line, f"salmon-f_{fraction}-seed_{seed}")
                outfile_expr = os.path.join(cell_line, f"gene_expr-f_{fraction}-seed_{seed}")
                queries.append((fq1, fq2, outdir_salmon, outfile_expr, args.cpus_per_run, args.transcript_gene_map))
    with mp.Pool(processes) as p:
        results = p.starmap(worker, queries)
        
    df = pd.DataFrame(results)
    df.columns = ['fastq1', 'fastq2', 'cmd', 'result']
    df.to_csv(args.output,sep="\t",index=False)
    
            
            

if __name__ == "__main__":
    main()