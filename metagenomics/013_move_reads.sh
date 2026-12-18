#!/bin/bash

#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --time=24:00:00
#SBATCH --mem=8g
#SBATCH --job-name=013_move_reads
#SBATCH --output=logs/013_move_reads.out
#SBATCH --error=logs/013_move_reads.err
cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/00_data/

RR=01_raw_reads
UNTAR=01_raw_untar

mkdir -p "$RR"

while read -r a b; do
    in1="$UNTAR/${a}_1.fq.gz"
    in2="$UNTAR/${a}_2.fq.gz"
    out1="$RR/${b}_1.fq.gz"
    out2="$RR/${b}_2.fq.gz"

    if [[ -f "$in1" ]]; then
        mv "$in1" "$out1"
        echo "moved $in1 to $out1"
    else
        echo "WARNING: $in1 not found, skipping"
    fi

    if [[ -f "$in2" ]]; then
        mv "$in2" "$out2"
        echo "moved $in2 to $out2"
    else
        echo "WARNING: $in2 not found, skipping"
    fi
done < $UNTAR/sampleName_clientId.txt

