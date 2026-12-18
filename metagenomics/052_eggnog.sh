#!/bin/bash

#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --cpus-per-task=128
#SBATCH --time=144:00:00
#SBATCH --mem=200g
#SBATCH --job-name=052_eggnog
#SBATCH --output=logs/052_eggnog.out
#SBATCH --error=logs/052_eggnog.err

module load devel/miniforge
conda activate eggnog_v2.1.12

cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/ 

#environment variables
BR=00_data/04_bins_renamed
EGG=00_data/05_bins_eggnog
OUT=02_report/05_eggnog

#create directory
mkdir -p $EGG
mkdir -p $OUT

# add to path
export PATH=~/.conda/envs/eggnog_v2.1.12:~/.conda/envs/eggnog_v2.1.12/bin:"$PATH"

# download eggnog databases
export EGGNOG_DATA_DIR=$TMPDIR
download_eggnog_data.py -y

# run emapper per sample
for FILE in $BR/*; do 
 # sampleid
 MAG=$(basename "$FILE")
 MAG="${MAG/.fna/}" 
 
 if [ -f "$OUT/$MAG.emapper.hits" ]; then #check if output files already generated
	 echo "already processed $MAG"
 else
 	 echo "start emapper for $MAG"

 	 emapper.py -i $FILE --itype metagenome -m diamond --no_file_comments --cpu 128 --dbmem --tax_scope "prokaryota_broad" --temp_dir $TMPDIR --output_dir $EGG -o $MAG # as in embl ebi pipeline
 	 echo "processed $MAG"
 fi
done

# copy relevant files to report
cp $EGG/*.annotations $OUT/