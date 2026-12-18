library(here)
library(venn)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

set.seed(1112)

#save switch
#save = TRUE
save = FALSE

# load meta

meta <- readRDS("clean/meta1.RDS")

# load proteins file with rel_abd

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS")

taxa_norm_imp <- readRDS("clean/6_gut_taxa_long_norm_imp_rel_abd_filtered.RDS")

taxonomy_norm_imp <- readRDS("clean/6_gut_taxonomy_long_norm_imp_rel_abd_filtered.RDS")

kegg_norm_imp <- readRDS("clean/6_gut_kegg_long_norm_imp_rel_abd_filtered.RDS") 

host_kegg_norm_imp <- readRDS("clean/6_gut_host_kegg_long_norm_imp_rel_abd_filtered.RDS")

# pcoa for proteins

do_ordination(proteins_norm_imp, title = "Proteingroups", save_name = "proteingroups_imp", save = save)
do_ordination(proteins_norm_imp, region = "ileum", title = "Proteingroups ileum", save_name = "proteingroups_ileum_imp", save = save) 
do_ordination(proteins_norm_imp, region = "faeces", title = "Proteingroups faeces", save_name ="proteingroups_faeces_imp", save = save)

# filter for host proteins

proteins_norm_imp_host <- proteins_norm_imp %>%
  filter(origin == "pig") %>%
  recalculate_rel_abd()

do_ordination(proteins_norm_imp_host)
do_ordination(proteins_norm_imp_host, region = "ileum", title = "Proteingroups host ileum", save_name = "proteingroups_host_ileum_imp", save = save) 
do_ordination(proteins_norm_imp_host, region = "faeces", title = "Proteingroups host faeces", save_name = "proteingroups_host_faeces_imp", save = save)

# filter for bacterial proteins

proteins_norm_imp_micro <- proteins_norm_imp %>%
  filter(origin == "micro") %>%
  recalculate_rel_abd()

do_ordination(proteins_norm_imp_micro)
do_ordination(proteins_norm_imp_micro, region = "ileum", title = "Proteingroups micro ileum", save_name = "proteingroups_micro_ileum_imp", save = save) # sig but not pairwise
do_ordination(proteins_norm_imp_micro, region = "faeces", title = "Proteingroups micro faeces", save_name = "proteingroups_micro_faeces_imp", save = save)

# for taxa

do_ordination(taxa_norm_imp)
do_ordination(taxa_norm_imp, region = "ileum", title = "Taxa ileum", save_name = "taxa_ileum_imp", save = save) # sig but not pairwise
do_ordination(taxa_norm_imp, region = "faeces", title = "Taxa faeces", save_name = "taxa_faeces_imp", save = save) 

# for taxa on genus level

do_ordination(filter_ktable(taxonomy_norm_imp, selected_rank = "G", selected_matrix = "ileal digesta", meta = meta),
              region = "ileum") # sig but not pairwise
do_ordination(filter_ktable(taxonomy_norm_imp, selected_rank = "G", selected_matrix = "faeces", meta = meta),
              region = "faeces")

# for taxa on family level

do_ordination(filter_ktable(taxonomy_norm_imp, selected_rank = "F", selected_matrix = "ileal digesta", meta = meta),
              region = "ileum")
do_ordination(filter_ktable(taxonomy_norm_imp, selected_rank = "F", selected_matrix = "faeces", meta = meta),
              region = "faeces")

# for kegg functions

do_ordination(kegg_norm_imp)
do_ordination(kegg_norm_imp, region = "ileum", title = "Kegg micro ileum", 
              save_name = "kegg_micro_ileum_imp", save = save) #sig
do_ordination(kegg_norm_imp, region = "faeces", title = "Kegg micro faeces", save_name = "kegg_micro_faeces_imp", save = save)

# for host kegg functions

do_ordination(host_kegg_norm_imp)
do_ordination(host_kegg_norm_imp, region = "ileum", title = "Kegg host ileum", save_name = "kegg_host_ileum_imp", save = save)
do_ordination(host_kegg_norm_imp, region = "faeces", title = "Kegg host faeces", save_name = "kegg_host_faeces_imp", save = save)

# for feed proteins

proteins_norm_imp_feed <- proteins_norm_imp %>%
  filter(origin %in% c("pea", "rape", "barley", "wheat")) %>%
  recalculate_rel_abd()


do_ordination(proteins_norm_imp_feed)
do_ordination(proteins_norm_imp_feed, region = "ileum", title = "Proteingroups feed ileum", save_name = "proteingroups_feed_ileum_imp", save = save) # sig 
do_ordination(proteins_norm_imp_feed, region = "faeces", title = "Proteingroups feed faeces", save_name = "proteingroups_feed_faeces_imp", save = save) # sig

# for only pea proteins

proteins_norm_imp_pea <- proteins_norm_imp %>%
  filter(origin %in% c("pea")) %>%
  recalculate_rel_abd()

do_ordination(proteins_norm_imp_pea)
do_ordination(proteins_norm_imp_pea, region = "ileum", title = "Proteingroups pea ileum", save_name = "proteingroups_pea_ileum_imp", save = save)
do_ordination(proteins_norm_imp_pea, region = "faeces", title = "Proteingroups pea faeces", save_name = "proteingroups_pea_faeces_imp", save = save) # sig between ACD and Ferms

