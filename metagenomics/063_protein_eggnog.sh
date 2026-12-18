#!/bin/bash

#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --cpus-per-task=128
#SBATCH --time=288:00:00
#SBATCH --mem=200g
#SBATCH --job-name=063_eggnog
#SBATCH --output=logs/063_eggnog.out
#SBATCH --error=logs/063_eggnog.err

module load devel/miniforge
conda activate eggnog_v2.1.12

cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/ 

#environment variables
BP=00_data/06_bins_prokka
PGprokka=00_data/06_pig_gut_prokka
BOUT=00_data/06_protein_eggnog
PGOUT=00_data/06_pig_gut_eggnog
BOUTreport=02_report/06_protein_eggnog
PGOUTreport=02_report/06_pig_gut_eggnog

#create directory
mkdir -p $BOUT
mkdir -p $PGOUT
mkdir -p $BOUTreport
mkdir -p $PGOUTreport

# add to path
export PATH=~/.conda/envs/eggnog_v2.1.12:~/.conda/envs/eggnog_v2.1.12/bin:"$PATH"

# download eggnog databases
export EGGNOG_DATA_DIR=$TMPDIR
download_eggnog_data.py -y

# run emapper per sample
for FILE in $BP/*.faa; do 
 # sampleid
 MAG=$(basename "$FILE")
 MAG="${MAG/.faa/}" 
 
 if [ -f "$BOUT/$MAG.emapper.hits" ]; then #check if output files already generated
	 echo "already processed $MAG"
 else
 	 echo "start emapper for $MAG"

 	 emapper.py -i $FILE --itype proteins -m diamond --no_file_comments --cpu 128 --dbmem --tax_scope "prokaryota_broad" --temp_dir $TMPDIR --output_dir $BOUT -o $MAG # as in embl ebi pipeline
 	 echo "processed $MAG"
 fi
done

# run emapper per sample for pig gut db
for FILE in $PGprokka/*.faa; do 
 MAG=$(basename "$FILE")
 MAG="${MAG/.faa/}" 
 
 if [ -f "$PGOUT/$MAG.emapper.hits" ]; then #check if output files already generated
	 echo "already processed $MAG"
 else
 	 echo "start emapper for $MAG"

 	 emapper.py -i $FILE --itype proteins -m diamond --no_file_comments --cpu 128 --dbmem --tax_scope "prokaryota_broad" --temp_dir $TMPDIR --output_dir $PGOUT -o $MAG # as in embl ebi pipeline
 	 echo "processed $MAG"
 fi
done

# copy relevant files to report
cp $BOUT/*.annotations $BOUTreport/
cp $PGOUT/*.annotations $PGOUTreport/
