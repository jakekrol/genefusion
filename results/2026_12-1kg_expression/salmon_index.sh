#!/usr/bin/env bash
url='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_37/GRCh37_mapping/gencode.v37lift37.transcripts.fa.gz'
wget $url
gunzip gencode.v37lift37.transcripts.fa.gz
salmon index -t gencode.v37lift37.transcripts.fa -i salmon_index -p 4 --gencode