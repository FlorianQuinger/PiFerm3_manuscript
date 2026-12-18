#!/bin/bash

#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --time=24:00:00
#SBATCH --mem=300g
#SBATCH --job-name=023_bbmap_db
#SBATCH --output=logs/023_bbmap_db.out
#SBATCH --error=logs/023_bbmap_db.err
cd /pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/00_data/00_databases

module load devel/miniforge
conda activate bbmap_v39.33

# download reference genomes
if [ ! -f GCF_000003025.6_Sscrofa11.1_genomic.fna.gz ]; then
	wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/025/GCF_000003025.6_Sscrofa11.1/GCF_000003025.6_Sscrofa11.1_genomic.fna.gz
	echo "downloading pig genome"
fi
if [ ! -f GCF_024323335.1_CAAS_Psat_ZW6_1.0_genomic.fna.gz ]; then
	wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/024/323/335/GCF_024323335.1_CAAS_Psat_ZW6_1.0/GCF_024323335.1_CAAS_Psat_ZW6_1.0_genomic.fna.gz
	echo "downloading pea genome"
fi
if [ ! -f GCF_018294505.1_IWGSC_CS_RefSeq_v2.1_genomic.fna.gz ]; then
	wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/018/294/505/GCF_018294505.1_IWGSC_CS_RefSeq_v2.1/GCF_018294505.1_IWGSC_CS_RefSeq_v2.1_genomic.fna.gz
	echo "downloading wheat genome"
fi
if [ ! -f GCF_904849725.1_MorexV3_pseudomolecules_assembly_genomic.fna.gz ]; then
	wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/904/849/725/GCF_904849725.1_MorexV3_pseudomolecules_assembly/GCF_904849725.1_MorexV3_pseudomolecules_assembly_genomic.fna.gz
	echo "downloading barley genome"
fi
if [ ! -f GCF_020379485.1_Da-Ae_genomic.fna.gz ]; then
	wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/020/379/485/GCF_020379485.1_Da-Ae/GCF_020379485.1_Da-Ae_genomic.fna.gz
	echo "downloading rape seed genome"
fi
if [ ! -f SILVA_138.2_Ref_NR99.fasta.gz ]; then
	wget https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz
	wget https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
	cat SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz > SILVA_138.2_Ref_NR99.fasta.gz
	echo "downloading SILVA database"
fi

# use script to split chromosomes
for i in GCF_*; do
 OUT="split_${i}"
 zcat $i | awk -v max_length=450000000 -f ../../01_code/023_bbmap_db_split.awk > $OUT
done

# concatenate all output files

cat split_GCF* > reference_split.fna
gzip reference_split.fna

#convert SILVA to DNA
esl-reformat -d -o SILVA_dna.fasta fasta SILVA_138.2_Ref_NR99.fasta.gz
gzip SILVA_dna.fasta

# shred ribosomal sequences
shred.sh in=SILVA_dna.fasta.gz out=SILVA_shredded.fa.gz length=80 minlength=70 overlap=40

echo "shredding done"

# map to reference genomes
bbmap.sh ref=reference_split.fna.gz in=SILVA_shredded.fa.gz outm=reference_mapped.sam minid=0.9 maxindel=2 -Xmx250g
#bbmap.sh ref=GCF_000003025.6_Sscrofa11.1_genomic.fna.gz in=SILVA_shredded.fa.gz outm=reference_mapped.sam minid=0.9 maxindel=2

echo "mapping done"

# mask reference genomes
bbmask.sh in=reference_split.fna.gz out=reference_masked.fa.gz entropy=0.7 sam=reference_mapped.sam

echo "masking done"
