library(here)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

meta <- readRDS("clean/meta1.RDS")

# gtdb v226 taxonomy

bac120 <- read_tsv("data/bac120_taxonomy_r226.tsv", col_names = F)
ar53 <- read_tsv("data/ar53_taxonomy_r226.tsv", col_names = F)

gtdb_v226 <- rbind(bac120, ar53) %>%
  dplyr::select(-X1) %>%
  mutate(X2 = str_remove_all(X2, "[a-z]__")) %>%
  separate(X2, into = c("K", "P", "C", "O", "F", "G", "S"), sep = ";") %>%
  distinct()

saveRDS(gtdb_v226, "clean/5_gtdb_v226_taxonomy.RDS")



############################################
# MAGs
############################################

## coverm relative abundance of genomes

coverms <- list.files("../PiFerm3_metagenomics/02_report/05_bins_coverm/", pattern = ".txt")

coverm_files <- list()
for (i in 1:length(coverms)) {
  filename <- coverms[i]
  sampleid <- str_remove(filename, ".txt")
  file <- read_tsv(paste0("../PiFerm3_metagenomics/02_report/05_bins_coverm/", filename)) %>%
    add_column(sampleid = sampleid)
  colnames(file) <- c("bin", "rel_abd", "reads", "sampleid")
  coverm_files[[i]] <- file
}

bin_rel_abd <- bind_rows(coverm_files) %>% 
  mutate(sampleid = str_remove(sampleid, "AP3_")) %>%
  dplyr::relocate(sampleid) 

unmapped_bins <- bin_rel_abd %>%
  filter(bin == "unmapped") %>%
  inner_join(meta, by = "sampleid")

unmapped_bins %>%
  group_by(matrix) %>%
  mutate(median = median(rel_abd),
         max= max(rel_abd),
         min = min(rel_abd)) %>%
  ungroup() %>%
  dplyr::select(matrix, min, max, median) %>%
  distinct()

ggplot(unmapped_bins, aes(x = matrix, y = rel_abd)) +
  geom_boxplot(outliers = F) +
  geom_quasirandom(width = 0.3) +
  labs(title = "Unmapped reads to bins") 

save_big("05_coverm_unmapped_bins")


## taxonomy gtdb-tk

gtdbtk_ar <- read_tsv("../PiFerm3_metagenomics/02_report/05_gtdbtk/gtdbtk.ar53.summary.tsv")
gtdbtk_bac <- read_tsv("../PiFerm3_metagenomics/02_report/05_gtdbtk/gtdbtk.bac120.summary.tsv")

gtdbtk_meta <- rbind(gtdbtk_ar, gtdbtk_bac) %>%
  dplyr::select(bin = user_genome, lineage = classification) %>%
  separate(lineage, into = c("R1", "P", "C", "O", "F", "G", "S"), sep = ";") %>%
  mutate(across(c("R1", "P", "C", "O", "F", "G", "S"), ~str_remove(., "^[a-z]{1}_+")),
         across(c("R1", "P", "C", "O", "F", "G", "S"), ~ifelse(. == "", NA, .)))

gtdbtk <- rbind(gtdbtk_ar, gtdbtk_bac) %>%
  dplyr::select(bin = user_genome, lineage = classification) %>%
  left_join(bin_rel_abd, by = "bin") 

gtdbtk_rel_abd <- gtdbtk %>%
  dplyr::select(bin, lineage, sampleid, rel_abd) %>%
  pivot_wider(names_from = "sampleid", values_from = "rel_abd") %>%
  pivot_longer(-c("bin", "lineage"), names_to = "sampleid", values_to = "rel_abd") %>%
  mutate(rel_abd = ifelse(is.na(rel_abd), 0, rel_abd)) %>% # replace NA with 0
  group_by(bin, lineage) %>%
  filter(sum(rel_abd) > 0) %>% # remove rows with only 0
  ungroup() %>%
  separate(lineage, into = c("R1", "P", "C", "O", "F", "G", "S"), sep = ";") %>%
  mutate(across(c("R1", "P", "C", "O", "F", "G", "S"), ~str_remove(., "^[a-z]{1}_+")),
         across(c("R1", "P", "C", "O", "F", "G", "S"), ~ifelse(. == "", NA, .))) %>%
  dplyr::select(bin, sampleid, rel_abd, "R1", P, C, O, "F", G, S) %>%
  recalculate_rel_abd()

saveRDS(gtdbtk_rel_abd, "clean/5_gtdbtk_bins_long_rel_abd.RDS")

gtdbtk_rel_abd_filtered <- filter_frequency_and_abundance(gtdbtk_rel_abd) # since relative abundance calculation of coverm includes not only the number of mapped reads and total reads, but also the coverage of the genome, there are some differences between reads/count and rel_abd

saveRDS(gtdbtk_rel_abd_filtered, "clean/5_gtdbtk_bins_long_rel_abd_filtered.RDS")

# apply to reads

gtdbtk_reads <- gtdbtk %>%
  dplyr::select(bin, lineage, sampleid, reads) %>%
  pivot_wider(names_from = "sampleid", values_from = "reads") %>%
  pivot_longer(-c("bin", "lineage"), names_to = "sampleid", values_to = "reads") %>%
  mutate(reads = ifelse(is.na(reads), 0, reads)) %>% # replace NA with 0
  group_by(bin, lineage) %>%
  filter(sum(reads) > 0) %>% # remove rows with only 0
  ungroup() %>%
  separate(lineage, into = c("R1", "P", "C", "O", "F", "G", "S"), sep = ";") %>%
  mutate(across(c("R1", "P", "C", "O", "F", "G", "S"), ~str_remove(., "^[a-z]{1}_+")),
         across(c("R1", "P", "C", "O", "F", "G", "S"), ~ifelse(. == "", NA, .))) %>%
  dplyr::select(bin, sampleid, reads, "R1", P, C, O, "F", G, S)

saveRDS(gtdbtk_reads, "clean/5_gtdbtk_bins_long_reads.RDS")

# gtdbtk_reads_filtered <- filter_frequency_and_abundance(gtdbtk_reads)

gtdbtk_reads_filtered <- gtdbtk_reads %>%
  inner_join(dplyr::select(gtdbtk_rel_abd_filtered, bin, sampleid), by = c("bin", "sampleid"))

saveRDS(gtdbtk_reads_filtered, "clean/5_gtdbtk_bins_long_reads_filtered.RDS")


# calculate taxonomy from bins

gtdbtk_tax_reads <- calculate_rank_abundance(gtdbtk_reads, sum_column = "reads")
saveRDS(gtdbtk_tax_reads, "clean/5_gtdbtk_taxonomy_bins_long_reads.RDS")

#gtdbtk_tax_reads_filtered <- filter_frequency_and_abundance_ktable(gtdbtk_tax_reads)
gtdbtk_tax_reads_filtered<- calculate_rank_abundance(gtdbtk_reads_filtered, sum_column = "reads")
saveRDS(gtdbtk_tax_reads_filtered, "clean/5_gtdbtk_taxonomy_bins_long_reads_filtered.RDS")

gtdbtk_tax_rel_abd <- calculate_rank_abundance(gtdbtk_rel_abd, sum_column = "rel_abd")
saveRDS(gtdbtk_tax_rel_abd, "clean/5_gtdbtk_taxonomy_bins_long_rel_abd.RDS")

#gtdbtk_tax_rel_abd_filtered <- filter_frequency_and_abundance_ktable(gtdbtk_tax_rel_abd)
gtdbtk_tax_rel_abd_filtered <- calculate_rank_abundance(gtdbtk_rel_abd_filtered, sum_column = "rel_abd")
saveRDS(gtdbtk_tax_rel_abd_filtered, "clean/5_gtdbtk_taxonomy_bins_long_rel_abd_filtered.RDS")

# eggnog functions from annotated prokka faa files


eggnogs <- list.files("../PiFerm3_metagenomics/02_report/06_protein_eggnog/", pattern = ".emapper.annotations")

eggnog_files <- list()
for (i in 1:length(eggnogs)) {
  filename <- eggnogs[i]
  bin <- str_remove(filename, ".emapper.annotations")
  file <- read_tsv(paste0("../PiFerm3_metagenomics/02_report/06_protein_eggnog/", filename)) %>%
    add_column(bin = bin)
  eggnog_files[[i]] <- file
}

eggnog_bins_meta <- bind_rows(eggnog_files) %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower) %>%
  dplyr::select(-c(seed_ortholog, "bin", evalue, score)) %>%
  dplyr::rename(gene = "#query") %>%
  distinct() %>%
  mutate(cog_accession = str_extract_all(eggnog_ogs, "COG\\d+@1"), # extracting root COGs
         cog_accession = str_remove_all(cog_accession, "@1"), # remove ndicators for root anc coerce
         cog_accession = ifelse(cog_accession == "character(0)", NA, str_remove_all(cog_accession, '[c()"\\s]'))) # insert NA if no COG exists and remove vector characters

eggnog_bins <- bind_rows(eggnog_files) %>% 
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower) %>%
  dplyr::rename(gene = "#query") %>%
  mutate(cog_accession = str_extract_all(eggnog_ogs, "COG\\d+@1"), # extracting root COGs
         cog_accession = str_remove_all(cog_accession, "@1"), # remove ndicators for root anc coerce
         cog_accession = ifelse(cog_accession == "character(0)", NA, str_remove_all(cog_accession, '[c()"\\s]'))) %>% # insert NA if no COG exists and remove vector characters
  left_join(bin_rel_abd, by = "bin")

saveRDS(eggnog_bins, "clean/5_eggnog_bins_long_raw.RDS")

# rel_abd and reads

eggnog_bins_reads <- eggnog_bins %>%
  dplyr::select(sampleid, gene, bin, reads) %>%
  group_by(sampleid, bin) %>%
  mutate(reads = as.integer(reads / length(bin))) %>%
  ungroup() %>%
  dplyr::select(gene, sampleid, reads) %>%
  inner_join(eggnog_bins_meta, by = "gene")

saveRDS(eggnog_bins_reads, file = "clean/5_eggnog_bins_long_reads.RDS")

eggnog_bins_reads_filtered <- eggnog_bins_reads %>%
  mutate(bin = str_extract(gene, "MGYG[A-Z0-9]+")) %>%
  inner_join(dplyr::select(gtdbtk_reads_filtered, bin, sampleid) %>% distinct(), by = c("bin", "sampleid")) %>%
  dplyr::select(-bin)

saveRDS(eggnog_bins_reads_filtered, file = "clean/5_eggnog_bins_long_reads_filtered.RDS")

eggnog_bins_rel_abd <- eggnog_bins %>%
  dplyr::select(sampleid, gene, bin, rel_abd) %>%
  group_by(sampleid, bin) %>%
  mutate(rel_abd = rel_abd / length(bin)) %>% # normalise the gene abundance by number of genes per bin
  ungroup() %>% # or distribute the abundance of the bin among the genes
  dplyr::select(gene, sampleid, rel_abd) %>%
  inner_join(eggnog_bins_meta, by = "gene") %>%
  recalculate_rel_abd() # because some reads were unmapped

saveRDS(eggnog_bins_rel_abd, file = "clean/5_eggnog_bins_long_rel_abd.RDS")


eggnog_bins_rel_abd_filtered <- eggnog_bins_rel_abd %>%
  mutate(bin = str_extract(gene, "MGYG[A-Z0-9]+")) %>%
  inner_join(dplyr::select(gtdbtk_rel_abd_filtered, bin, sampleid) %>% distinct(), by = c("bin", "sampleid")) %>%
  dplyr::select(-bin) %>%
  recalculate_rel_abd()

saveRDS(eggnog_bins_rel_abd_filtered, file = "clean/5_eggnog_bins_long_rel_abd_filtered.RDS")

eggnog_bins_tax_combined_long_rel_abd_filtered <- eggnog_bins_rel_abd_filtered %>%
  mutate(bin = str_extract(gene, "MGYG[A-Z0-9]+")) %>%
  left_join(gtdbtk_meta, by = "bin")
  
saveRDS(eggnog_bins_tax_combined_long_rel_abd_filtered, file = "clean/5_eggnog_bins_tax_combined_long_rel_abd_filtered.RDS")

# to KEGG

kegg_bins_reads <- calculate_kegg_abundance(eggnog_bins_reads, abundance_column = "reads")
saveRDS(kegg_bins_reads, "clean/5_kegg_bins_long_reads.RDS")

#kegg_bins_reads_filtered <- filter_frequency_and_abundance(kegg_bins_reads)
kegg_bins_reads_filtered <- calculate_kegg_abundance(eggnog_bins_reads_filtered, abundance_column = "reads")
saveRDS(kegg_bins_reads_filtered, "clean/5_kegg_bins_long_reads_filtered.RDS")

kegg_bins_rel_abd <- calculate_kegg_abundance(eggnog_bins_rel_abd, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(kegg_bins_rel_abd, "clean/5_kegg_bins_long_rel_abd.RDS")

#kegg_bins_rel_abd_filtered <- filter_frequency_and_abundance(kegg_bins_rel_abd)
kegg_bins_rel_abd_filtered <- calculate_kegg_abundance(eggnog_bins_rel_abd_filtered, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(kegg_bins_rel_abd_filtered, "clean/5_kegg_bins_long_rel_abd_filtered.RDS")

# to GO

go_bins_reads <- calculate_go_abundance(eggnog_bins_reads, abundance_column = "reads")
saveRDS(go_bins_reads, "clean/5_go_bins_long_reads.RDS")

#go_bins_reads_filtered <- filter_frequency_and_abundance(go_bins_reads)
go_bins_reads_filtered <- calculate_go_abundance(eggnog_bins_reads_filtered, abundance_column = "reads")
saveRDS(go_bins_reads_filtered, "clean/5_go_bins_long_reads_filtered.RDS")

go_bins_rel_abd <- calculate_go_abundance(eggnog_bins_rel_abd, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(go_bins_rel_abd, "clean/5_go_bins_long_rel_abd.RDS")

#go_bins_rel_abd_filtered <- filter_frequency_and_abundance(go_bins_rel_abd)
go_bins_rel_abd_filtered <- calculate_go_abundance(eggnog_bins_rel_abd_filtered, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(go_bins_rel_abd_filtered, "clean/5_go_bins_long_rel_abd_filtered.RDS")

# to COG

cog_bins_reads <- calculate_cog_abundance(eggnog_bins_reads, abundance_column = "reads")
saveRDS(cog_bins_reads, "clean/5_cog_bins_long_reads.RDS")

#cog_bins_reads_filtered <- filter_frequency_and_abundance(cog_bins_reads)
cog_bins_reads_filtered <- calculate_cog_abundance(eggnog_bins_reads_filtered, abundance_column = "reads")
saveRDS(cog_bins_reads_filtered, "clean/5_cog_bins_long_reads_filtered.RDS")

cog_bins_rel_abd <- calculate_cog_abundance(eggnog_bins_rel_abd, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(cog_bins_rel_abd, "clean/5_cog_bins_long_rel_abd.RDS")

#cog_bins_rel_abd_filtered <- filter_frequency_and_abundance(cog_bins_rel_abd)
cog_bins_rel_abd_filtered <- calculate_cog_abundance(eggnog_bins_rel_abd_filtered, abundance_column = "rel_abd") %>%
  recalculate_rel_abd()
saveRDS(cog_bins_rel_abd_filtered, "clean/5_cog_bins_long_rel_abd_filtered.RDS")

# to CAZY

cazy_bins_reads <- calculate_cazy_abundance(eggnog_bins_reads, abundance_column = "reads", cazy_column = "cazy2")
saveRDS(cazy_bins_reads, "clean/5_cazy_bins_long_reads.RDS")

#cazy_bins_reads_filtered <- filter_frequency_and_abundance(cazy_bins_reads)
cazy_bins_reads_filtered <- calculate_cazy_abundance(eggnog_bins_reads_filtered, abundance_column = "reads", cazy_column = "cazy2")
saveRDS(cazy_bins_reads_filtered, "clean/5_cazy_bins_long_reads_filtered.RDS")

cazy_bins_rel_abd <- calculate_cazy_abundance(eggnog_bins_rel_abd, abundance_column = "rel_abd", cazy_column = "cazy2") %>%
  recalculate_rel_abd()
saveRDS(cazy_bins_rel_abd, "clean/5_cazy_bins_long_rel_abd.RDS")

#cazy_bins_rel_abd_filtered <- filter_frequency_and_abundance(cazy_bins_rel_abd)
cazy_bins_rel_abd_filtered <- calculate_cazy_abundance(eggnog_bins_rel_abd_filtered, abundance_column = "rel_abd", cazy_column = "cazy2") %>%
  recalculate_rel_abd()
saveRDS(cazy_bins_rel_abd_filtered, "clean/5_cazy_bins_long_rel_abd_filtered.RDS")