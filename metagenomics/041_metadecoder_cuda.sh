#!/bin/bash

#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --gres=gpu:a30:1
#SBATCH --time=24:00:00
#SBATCH --mem=120g
#SBATCH --job-name=041_metadecoder_cuda
#SBATCH --output=logs/041_metadecoder_cuda.out
#SBATCH --error=logs/041_metadecoder_cuda.err
cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics

module load devel/miniforge
conda activate metadecoder_v1.2.1

#environment variables
RC=00_data/02_reads_clean
FC=00_data/03_contigs_filtered
BT=00_data/03_contigs_bowtie2
BM=00_data/04_bins_metadecoder_cuda

#create directory
mkdir -p $BM
mkdir -p $BM/coverage
mkdir -p $BM/seed

# process each sample on its own (single sample binning)
for inp1 in $RC/*_1.fq.gz; do 
	inp2=${inp1/_1.fq.gz/_2.fq.gz} #replace _1 with _2
	# specify directory for each sample
	sampleid=$(basename "${inp1/_1.fq.gz/}")
	
	if [ -d "$BM/$sampleid" ]; then # check if folder already exists
		echo "$sampleid already processed"
	else
		# obtain coverage of contigs
		metadecoder coverage --threads 32 -b $BT/bam_sorted/${sampleid}.sorted.bam -o $BM/coverage/${sampleid}.coverage

		# map single copy marker genes to the assembly
		metadecoder seed --threads 32 -f $FC/$sampleid/final.contigs.fa -o $BM/seed/${sampleid}.seed

		# create sample individual folders for bin output
		mkdir -p $BM/$sampleid
		# cluster contigs
		metadecoder cluster --min_sequence_length 2500 -f $FC/$sampleid/final.contigs.fa -c $BM/coverage/${sampleid}.coverage -s $BM/seed/${sampleid}.seed -o $BM/$sampleid/bin.metadecoder
		
		#remove temporary files in base directory
		rm final.contigs*

		echo "processed sample $sampleid"
	fi
done
