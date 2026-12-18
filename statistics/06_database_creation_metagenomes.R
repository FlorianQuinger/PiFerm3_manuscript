library(here)

source(here("0_general_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

# load pig_gut genomes-all_metadata.tsv file

metadata_pig_gut <- read_tsv("../../../Bioinformatics/MetaLab_MAG/databases/pig_gut/genomes-all_metadata.tsv")

# load reannotation with GTDBKtk 226

pig_gut_classification_ar <- read_tsv("../PiFerm3_metagenomics/02_report/06_pig_gut_gtdbtk/gtdbtk.ar53.summary.tsv") 
pig_gut_classification_ba <- read_tsv("../PiFerm3_metagenomics/02_report/06_pig_gut_gtdbtk/gtdbtk.bac120.summary.tsv") 

pig_gut_classification <- rbind(pig_gut_classification_ar, pig_gut_classification_ba) %>%
  dplyr::select(Genome = user_genome, classification)

# replace old taxonomy in metadata

unrelevant_genomes <- !(metadata_pig_gut$Genome %in% pig_gut_classification$Genome)

metadata_pig_gut <- metadata_pig_gut %>%
  inner_join(pig_gut_classification, by = "Genome") %>%
  mutate(Lineage = classification) %>%
  dplyr::select(-classification)

# create own metadata

# load bin stats

bin_stats <- read_tsv("../PiFerm3_metagenomics/02_report/05_bin_assembly_stats/stats.txt") %>%
  mutate(bin = str_remove(filename, "/pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/00_data/04_bins_renamed/"),
         bin = str_remove(bin, ".fna")) %>%
  dplyr::select(bin, length = contig_bp, contigs = n_contigs, N50 = ctg_L50, L50 = ctg_N50, gc = gc_avg) 

# load bin quality

# match renamed bins to previous bins with quality scores
bin_to_bin_renamed <- read_tsv("../PiFerm3_metagenomics/01_code/logs/047_rename.out", col_names = F) %>%
  mutate(clean = str_remove(X1, "renamed "), 
         clean = str_remove(clean, "to "),
         bin = str_extract(clean, "^[A-Za-z0-9_.]+"),
         bin_renamed = str_extract(clean, "[A-Z0-9]+$")) %>%
  dplyr::select(bin, bin_renamed)

bin_quality <- read_tsv("../PiFerm3_metagenomics/02_report/04_checkm2/quality_report.tsv") %>%
  inner_join(bin_to_bin_renamed, by = c("Name" = "bin")) %>%
  dplyr::select(bin = bin_renamed, Completeness, Contamination) 

# load bin classification

bin_classification_ar <- read_tsv("../PiFerm3_metagenomics/02_report/05_gtdbtk/gtdbtk.ar53.summary.tsv") 
bin_classification_ba <- read_tsv("../PiFerm3_metagenomics/02_report/05_gtdbtk/gtdbtk.bac120.summary.tsv") 

bin_classification <- rbind(bin_classification_ar, bin_classification_ba) %>%
  dplyr::select(bin = user_genome, classification)

# create own metadata

metadata_own <- bin_stats %>%
  inner_join(bin_quality, by = "bin") %>%
  inner_join(bin_classification, by = "bin") %>%
  mutate(Genome_type = "MAG", rRNA_5S = 0, rRNA_16S = 0, rRNA_23S = 0, tRNAs = 0, Genome_accession = NA, Species_rep = NA, Sample_accession = "PiFerm3", Study_accession = "PiFerm", Country = "Germany", Continent = "Europe", FTP_download = NA) %>%
  dplyr::select(Genome = bin, Genome_type, Length = length, N_contigs = contigs, N50, GC_content = gc, Completeness,
                Contamination, rRNA_5S, rRNA_16S, rRNA_23S, tRNAs, Genome_accession, Species_rep, 
                Lineage = classification, Sample_accession, Study_accession, Country, Continent, FTP_download)

# For database with merged databases

merge <- str_remove(list.files("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_merge/original_db/"), ".faa$")

genomes_all_metadata_merge <- rbind(metadata_pig_gut, metadata_own) %>%
  filter(Genome %in% merge)

write_tsv(genomes_all_metadata_merge, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_merge/genomes-all_metadata.tsv")

# For database with dereplicated MAGs

drep <- str_remove(list.files("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_drep/original_db/"), ".faa$")

genomes_all_metadata_drep <- genomes_all_metadata_merge %>%
  filter(Genome %in% drep)

write_tsv(genomes_all_metadata_drep, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_drep/genomes-all_metadata.tsv")

# For own database

write_tsv(metadata_own, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_own/genomes-all_metadata.tsv")

# create database by replacing pig_gut genomes with own genomes if they have the same 

own_dreplicated <- metadata_own %>%
  group_by(Lineage) %>%
  mutate(n = length(Lineage),
         score = Completeness - Contamination, # calculate score to take both into account
         rank = row_number(desc(score))) %>%
  ungroup() %>%
  filter(rank == 1) # only choose the best unreplicated bins

genomes_all_metadata_dreplicated <- metadata_pig_gut %>% # remove Lineages that are in own set of bins
  filter(!Lineage %in% own_dreplicated$Lineage)

genomes_all_metadata_drep2 <- rbind(metadata_pig_gut, metadata_own) %>%
  filter(Genome %in% c(own_dreplicated$Genome, genomes_all_metadata_dreplicated$Genome))

write_tsv(genomes_all_metadata_drep2, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_drep2/genomes-all_metadata.tsv")

# copy all relevant files

for (i in 1:nrow(genomes_all_metadata_drep2)) {
  genome <- genomes_all_metadata_drep2$Genome[i]
  
  file.copy(from = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_merge/eggNOG/", genome, "_eggNOG.tsv"),
            to = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_drep2/eggNOG/", genome, "_eggNOG.tsv"))
  
  file.copy(from = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_merge/original_db/", genome, ".faa"),
            to = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.2_drep2/original_db/", genome, ".faa"))
}

# Create own metadata for pig gut 1.3

# load bin stats

bin_stats_AP2 <- read_tsv("../PiFerm2_metagenomics/02_report/05_assembly_stats/stats.txt") %>%
  mutate(bin = str_remove(filename, "/pfs/10/work/ho_yogau97-PiFerm2/PiFerm2_metagenomics/00_data/04_bins_renamed/"),
         bin = str_remove(bin, ".fna")) %>%
  dplyr::select(bin, length = contig_bp, contigs = n_contigs, N50 = ctg_L50, L50 = ctg_N50, gc = gc_avg) 

# load bin quality

# match renamed bins to previous bins with quality scores
bin_to_bin_renamed_AP2 <- read_tsv("../PiFerm2_metagenomics/01_code/logs/047_rename.out", col_names = F) %>%
  mutate(clean = str_remove(X1, "renamed "), 
         clean = str_remove(clean, "to "),
         bin = str_extract(clean, "^[A-Za-z0-9_.]+"),
         bin_renamed = str_extract(clean, "[A-Z0-9]+$")) %>%
  dplyr::select(bin, bin_renamed)

bin_quality_AP2 <- read_tsv("../PiFerm2_metagenomics/02_report/04_checkm2/quality_report.tsv") %>%
  inner_join(bin_to_bin_renamed_AP2, by = c("Name" = "bin")) %>%
  dplyr::select(bin = bin_renamed, Completeness, Contamination) 

# load bin classification with gtdb 226 for AP2 and AP3 bins

bin_classification_ar_AP2 <- read_tsv("../PiFerm3_metagenomics/02_report/07_AP2_gtdbtk/gtdbtk.ar53.summary.tsv") 
bin_classification_ba_AP2 <- read_tsv("../PiFerm3_metagenomics/02_report/07_AP2_gtdbtk/gtdbtk.bac120.summary.tsv") 

bin_classification_AP2 <- rbind(bin_classification_ar_AP2, bin_classification_ba_AP2) %>%
  dplyr::select(bin = user_genome, classification)

# rename and combine bin_stats

bin_stats_comb <- rbind(mutate(bin_stats_AP2, bin = str_replace(bin, "MGYGPF", "MGYGPFAP2")),
                        mutate(bin_stats, bin = str_replace(bin, "MGYGPF", "MGYGPFAP3")))

# rename and combine bin quality

bin_quality_comb <- rbind(mutate(bin_quality_AP2, bin = str_replace(bin, "MGYGPF", "MGYGPFAP2")),
                        mutate(bin_quality, bin = str_replace(bin, "MGYGPF", "MGYGPFAP3")))

# create own metadata

metadata_own_AP2 <- bin_stats_comb %>%
  inner_join(bin_quality_comb, by = "bin") %>%
  inner_join(bin_classification_AP2, by = "bin") %>%
  mutate(Genome_type = "MAG", rRNA_5S = 0, rRNA_16S = 0, rRNA_23S = 0, tRNAs = 0, Genome_accession = NA, Species_rep = NA, Sample_accession = ifelse(str_detect(bin, "MGYGPFAP2"), "PiFerm2", "PiFerm3"), Study_accession = "PiFerm", Country = "Germany", Continent = "Europe", FTP_download = NA) %>%
  dplyr::select(Genome = bin, Genome_type, Length = length, N_contigs = contigs, N50, GC_content = gc, Completeness,
                Contamination, rRNA_5S, rRNA_16S, rRNA_23S, tRNAs, Genome_accession, Species_rep, 
                Lineage = classification, Sample_accession, Study_accession, Country, Continent, FTP_download)

# For database with merged databases

merge_AP2 <- str_remove(list.files("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_merge/original_db/"), ".faa$")

genomes_all_metadata_merge_AP2 <- rbind(metadata_pig_gut, metadata_own_AP2) %>%
  filter(Genome %in% merge_AP2)

write_tsv(genomes_all_metadata_merge_AP2, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_merge/genomes-all_metadata.tsv")

# For database with dereplicated MAGs

drep_AP2 <- str_remove(list.files("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_drep/original_db/"), ".faa$")

genomes_all_metadata_drep_AP2 <- genomes_all_metadata_merge_AP2 %>%
  filter(Genome %in% drep_AP2)

write_tsv(genomes_all_metadata_drep_AP2, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_drep/genomes-all_metadata.tsv")

# For own database

write_tsv(metadata_own_AP2, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_own/genomes-all_metadata.tsv")

# create database by replacing pig_gut genomes with own genomes if they have the same 

own_dreplicated_AP2 <- metadata_own_AP2 %>%
  group_by(Lineage) %>%
  mutate(n = length(Lineage),
         score = Completeness - Contamination, # calculate score to take both into account
         rank = row_number(desc(score))) %>%
  ungroup() %>%
  filter(rank == 1) # only choose the best unreplicated bins

genomes_all_metadata_dreplicated_AP2 <- metadata_pig_gut %>% # remove Lineages that are in own set of bins
  filter(!Lineage %in% own_dreplicated$Lineage)

genomes_all_metadata_drep2_AP2 <- rbind(metadata_pig_gut, metadata_own_AP2) %>%
  filter(Genome %in% c(own_dreplicated_AP2$Genome, genomes_all_metadata_dreplicated_AP2$Genome))

write_tsv(genomes_all_metadata_drep2_AP2, "../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_drep2/genomes-all_metadata.tsv")

# copy all relevant files

for (i in 1:nrow(genomes_all_metadata_drep2_AP2)) {
  genome <- genomes_all_metadata_drep2_AP2$Genome[i]
  
  file.copy(from = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_merge/eggNOG/", genome, "_eggNOG.tsv"),
            to = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_drep2/eggNOG/", genome, "_eggNOG.tsv"))
  
  file.copy(from = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_merge/original_db/", genome, ".faa"),
            to = paste0("../../../Bioinformatics/MetaLab_MAG_1.1/db/pig_gut1.3_drep2/original_db/", genome, ".faa"))
}
