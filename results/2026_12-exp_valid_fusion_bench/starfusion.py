#!/usr/bin/env python3

import argparse
import glob
import pandas as pd
import os
import shutil
import subprocess
parser = argparse.ArgumentParser()
parser.add_argument("--output", default="starfusion.log")
parser.add_argument("--cpus", default=8)
parser.add_argument("--genome_lib_dir", default="/data/jake/FusionAnnotator/genome_lib_dir")
args = parser.parse_args()
args.cpus = int(args.cpus)

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]

def run(cmd: str):
    print(f"# running cmd: {cmd}")
    result = subprocess.run(cmd,shell=True)
    return result.returncode

def starfusion(fq1: str, fq2: str, genome_lib_dir: str, output_dir: str, cpus: int):
    cmd = f"STAR-Fusion --genome_lib_dir {genome_lib_dir} "
    cmd += f"--left_fq {fq1} --right_fq {fq2} "
    cmd += f"--output_dir {output_dir} --CPU {cpus}"
    return run(cmd)

def validate_executables():
    assert shutil.which("STAR-Fusion")

def validate_args():
    assert os.path.exists(args.genome_lib_dir)

def main():
    validate_executables()
    validate_args()
    results = []
    for cell_line in CELL_LINES:
        for fraction in FRACTIONS:
            fq1 = os.path.join(cell_line, f"{fraction}_1.fastq")
            fq2 = os.path.join(cell_line, f"{fraction}_2.fastq")
            output_dir = os.path.join(cell_line, f"star_fusion_{fraction}")
            result = starfusion(fq1, fq2, args.genome_lib_dir, output_dir, args.cpus)
            results.append((cell_line, fraction, result))
    df = pd.DataFrame(results)
    df.columns=['cell_line', 'downsample_fraction', 'result']
    df.to_csv(args.output,sep="\t",index=False)
    
            
            

if __name__ == "__main__":
    main()