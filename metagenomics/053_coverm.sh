#!/bin/bash

#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --cpus-per-task=64
#SBATCH --time=48:00:00
#SBATCH --mem=120g
#SBATCH --job-name=053_coverm
#SBATCH --output=logs/053_coverm.out
#SBATCH --error=logs/053_coverm.err
cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics

module load devel/miniforge
conda activate coverm_v0.7.0

#environment variables
RC=00_data/02_reads_clean
BR=00_data/04_bins_renamed
OUT=02_report/05_bins_coverm

#create directory
mkdir -p $OUT

# loop over all read files
for inp1 in $RC/*_1.fq.gz; do 
	inp2=${inp1/_1.fq.gz/_2.fq.gz} #replace _1 with _2
	#sampleid
	sampleid=$MC/$(basename "${inp1/_1.fq.gz/}")
	#CoverM
	coverm genome -m relative_abundance count -1 $inp1 -2 $inp2 --genome-fasta-directory $BR -o $OUT/"$sampleid".txt -x fna -t 64 --min-covered-fraction 0 #min covered fraction to allow counts 
	echo "processed $inp1"
done
