library(here)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

#save switch
#save = TRUE
save = FALSE

# load meta

meta <- readRDS("clean/meta1.RDS") 

# load taxonomy files

gtdbtk_reads <- readRDS("clean/5_gtdbtk_bins_long_reads.RDS")
gtdbtk_reads_filtered <- readRDS("clean/5_gtdbtk_bins_long_reads_filtered.RDS")

gtdbtk_rel_abd <- readRDS("clean/5_gtdbtk_bins_long_rel_abd.RDS") 
gtdbtk_rel_abd_filtered <- readRDS("clean/5_gtdbtk_bins_long_rel_abd_filtered.RDS") 

gtdbtk_tax_reads <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_reads.RDS") 
gtdbtk_tax_reads_filtered <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_reads_filtered.RDS") 

gtdbtk_tax_rel_abd <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_rel_abd.RDS")
gtdbtk_tax_rel_abd_filtered <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_rel_abd_filtered.RDS")

taxonomy <- gtdbtk_reads %>%
  dplyr::select(bin, P, C, O, F, G, S) %>%
  distinct()

# load function files

# function files

eggnog <- readRDS("clean/5_eggnog_bins_long_raw.RDS") %>%# eggnog meta
  dplyr::select(-c(evalue, score, sampleid, reads, rel_abd)) %>%
  distinct()

eggnog_reads <- readRDS("clean/5_eggnog_bins_long_reads.RDS")
eggnog_reads_filtered <- readRDS("clean/5_eggnog_bins_long_reads_filtered.RDS")

eggnog_rel_abd <- readRDS("clean/5_eggnog_bins_long_rel_abd.RDS")
eggnog_rel_abd_filtered <- readRDS("clean/5_eggnog_bins_long_rel_abd_filtered.RDS")

kegg_reads <- readRDS("clean/5_kegg_bins_long_reads.RDS")
kegg_reads_filtered <- readRDS("clean/5_kegg_bins_long_reads_filtered.RDS") 

kegg_rel_abd <- readRDS("clean/5_kegg_bins_long_rel_abd.RDS")
kegg_rel_abd_filtered <- readRDS("clean/5_kegg_bins_long_rel_abd_filtered.RDS")

go_reads <- readRDS("clean/5_go_bins_long_reads.RDS")
go_reads_filtered <- readRDS("clean/5_go_bins_long_reads_filtered.RDS") 

go_rel_abd <- readRDS("clean/5_go_bins_long_rel_abd.RDS")
go_rel_abd_filtered <- readRDS("clean/5_go_bins_long_rel_abd_filtered.RDS") 

cog_reads_filtered <- readRDS("clean/5_cog_bins_long_reads_filtered.RDS") 

cog_rel_abd <- readRDS("clean/5_cog_bins_long_rel_abd.RDS") 
cog_rel_abd_filtered <- readRDS("clean/5_cog_bins_long_rel_abd_filtered.RDS") 

cazy_reads_filtered <- readRDS("clean/5_cazy_bins_long_reads_filtered.RDS") 

cazy_rel_abd <- readRDS("clean/5_cazy_bins_long_rel_abd.RDS") 
cazy_rel_abd_filtered <- readRDS("clean/5_cazy_bins_long_rel_abd_filtered.RDS")

# load func taxa combined frame

func_tax_combined <- readRDS("clean/5_eggnog_bins_tax_combined_long_rel_abd_filtered.RDS")

# Alpha diversity
## observed species

observed_species <- gtdbtk_reads %>%
  mutate(reads = ifelse(reads > 0, 1, 0)) %>% # set to absence presence
  group_by(sampleid) %>%
  summarise(observed = sum(reads))

## shannon

gtdbtk_rel_abd_matrix <- gtdbtk_rel_abd %>%
  dplyr::select(bin, rel_abd, sampleid) %>%
  pivot_wider(names_from = "bin", values_from = "rel_abd") %>%
  column_to_rownames("sampleid") 

shannon <- tibble(sampleid = rownames(gtdbtk_rel_abd_matrix),
                  shannon = vegan::diversity(gtdbtk_rel_abd_matrix[,-1], index = "shannon"),
                  simpson = vegan::diversity(gtdbtk_rel_abd_matrix[,-1], index = "invsimpson"))

# plot

alpha <- observed_species %>%
  inner_join(shannon, by = "sampleid") %>%
  inner_join(meta, by = "sampleid")

ggplot(pivot_longer(alpha, c(shannon, observed, simpson), names_to = "index", values_to = "value"), aes(x = diet, y = value)) +
  geom_boxplot(outliers = F) +
  geom_quasirandom() +
  facet_wrap(vars(matrix, index), scales = "free_y")

# comparison 

alpha_il <- select_matrix(alpha, "ileal digesta")
alpha_fa <- select_matrix(alpha, "faeces")

comp_obs_il <- combined_comparison(select_response(alpha_il, "observed"), transformation = "test")
comp_shannon_il <- combined_comparison(select_response(alpha_il, "shannon"), transformation = "test")
comp_simpson_il <- combined_comparison(select_response(alpha_il, "simpson"), transformation = "test")
#comp_obs_fa <- combined_comparison(select_response(alpha_fa, "observed"), transformation = "test")
comp_shannon_fa <- combined_comparison(select_response(alpha_fa, "shannon"), transformation = "test")
comp_simpson_fa <- combined_comparison(select_response(alpha_fa, "simpson"), transformation = "test")

table_obs_il <- create_results_table(select_response(alpha_il, "observed"), comp_obs_il, response = "observed_il")
table_shannon_il <- create_results_table(select_response(alpha_il, "shannon"), comp_shannon_il, response = "shannon_il")
table_simpson_il <- create_results_table(select_response(alpha_il, "simpson"), comp_simpson_il, response = "simpson_il")
#table_obs_fa <- create_results_table(select_response(alpha_fa, "observed"), comp_obs_fa, response = "observed species")
table_shannon_fa <- create_results_table(select_response(alpha_fa, "shannon"), comp_shannon_fa, response = "shannon_fa")
table_simpson_fa <- create_results_table(select_response(alpha_fa, "simpson"), comp_simpson_fa, response = "simpson_fa")


table_alpha <- table_obs_il %>%
  inner_join(table_shannon_il, by = "diet") %>%
  inner_join(table_simpson_il, by = "diet") %>%
  #inner_join(table_obs_fa, by = "diet") %>%
  inner_join(table_shannon_fa, by = "diet") %>%
  inner_join(table_simpson_fa, by = "diet")

write_tsv(table_alpha, "tables/54_bins_alpha_div.txt")

# Beta diversity of taxonomy

do_ordination(gtdbtk_rel_abd)

do_ordination(gtdbtk_rel_abd, region = "ileum", title = "Taxonomy bins ileum", save_name = "54_pcoa_tax_ileum_bins", save = save)

do_ordination(gtdbtk_rel_abd, region = "faeces", title = "Taxonomy bins faeces", save_name = "54_pcoa_tax_faeces_bins", save = save)

do_ordination(kegg_rel_abd, region = "ileum", title = "Kegg bins ileal digesta", save_name = "54_pcoa_func_ileum_bins", save = save)

do_ordination(kegg_rel_abd, region = "faeces", title = "Kegg bins faeces", save_name = "54_pcoa_func_faeces_bins", save = save)


# Taxa barplots ileal digesta

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "P", selected_matrix = "ileal digesta", 
                         title = "Phyla ileal digesta", save_name = "54_taxa_barplot_ileum_bins_phylum", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "C", selected_matrix = "ileal digesta", 
                         title = "Classes ileal digesta", save_name = "54_taxa_barplot_ileum_bins_class", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "O", selected_matrix = "ileal digesta", 
                         title = "Order ileal digesta", save_name = "54_taxa_barplot_ileum_bins_order", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "F", selected_matrix = "ileal digesta", 
                         title = "Family ileal digesta", save_name = "54_taxa_barplot_ileum_bins_family", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "G", selected_matrix = "ileal digesta", 
                         title = "Genus ileal digesta", save_name = "54_taxa_barplot_ileum_bins_genus", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", selected_matrix = "ileal digesta", 
                         title = "Species ileal digesta", save_name = "54_taxa_barplot_ileum_bins_species", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", selected_matrix = "ileal digesta", 
                         title = "Species ileal digesta", save_name = "54_taxa_barplot_ileum_bins_species_animal_effect", save = save,
                         grouping_factors = c("animal", "diet"))

gtdbtk_tax_rel_abd %>%
  filter_ktable(meta = meta, selected_matrix = "ileal digesta", selected_rank = "S") %>%
  group_by(name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop") %>%
  arrange(desc(rel_abd))

# Taxa barplot faeces

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "P", selected_matrix = "faeces", 
                         title = "Phyla faeces", save_name = "54_taxa_barplot_faeces_bins_phylum", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "C", selected_matrix = "faeces", 
                         title = "Classes faeces", save_name = "54_taxa_barplot_faeces_bins_class", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "O", selected_matrix = "faeces", 
                         title = "Order faeces", save_name = "54_taxa_barplot_faeces_bins_order", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "F", selected_matrix = "faeces", 
                         title = "Family faeces", save_name = "54_taxa_barplot_faeces_bins_family", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "G", selected_matrix = "faeces", 
                         title = "Genus faeces", save_name = "54_taxa_barplot_faeces_bins_genus", save = save)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", selected_matrix = "faeces", 
                         title = "Species faeces", save_name = "54_taxa_barplot_faeces_bins_species", save = save,
                         threshold = 0.6)

taxa_barplot_from_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", selected_matrix = "faeces", 
                         title = "Species faeces", save_name = "54_taxa_barplot_faeces_bins_species_animal_effect", save = save, 
                         grouping_factors = c("animal", "diet"))

gtdbtk_tax_rel_abd %>%
  filter_ktable(meta = meta, selected_matrix = "faeces", selected_rank = "S") %>%
  group_by(name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop") %>%
  arrange(desc(rel_abd))

# #differential abundance

# ileal digesta

il_ancom_P <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "P", 
                                       selected_matrix = "ileal digesta")

il_ancom_C <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "C", 
                                       selected_matrix = "ileal digesta")

il_ancom_O <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "O", 
                                       selected_matrix = "ileal digesta")

il_ancom_F <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "F", 
                                       selected_matrix = "ileal digesta")

il_ancom_G <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "G", 
                                       selected_matrix = "ileal digesta")

il_ancom_S <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                       selected_matrix = "ileal digesta")

il_ancom_low <- perform_ancombc_and_plot(ktable = dplyr::select(gtdbtk_reads_filtered, bin, sampleid, reads),
                                         meta = meta, selected_rank = "low", selected_matrix = "ileal digesta")


# faeces

fa_ancom_P <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "P", 
                                       selected_matrix = "faeces")

fa_ancom_C <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "C", 
                                       selected_matrix = "faeces")

fa_ancom_O <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "O", 
                                       selected_matrix = "faeces")

fa_ancom_F <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "F", 
                                       selected_matrix = "faeces")

fa_ancom_G <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "G", 
                                       selected_matrix = "faeces")

fa_ancom_S <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                       selected_matrix = "faeces")

fa_ancom_low <- perform_ancombc_and_plot(ktable = dplyr::select(gtdbtk_reads_filtered, bin, sampleid, reads),
                                         meta = meta, selected_rank = "low", selected_matrix = "faeces")

# extract significant taxa

il_p_sig <- create_venn_for_sig(il_ancom_P, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "P", save_name = "tax", save = save)
il_c_sig <- create_venn_for_sig(il_ancom_C, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "C", save_name = "tax", save = save)
il_o_sig <- create_venn_for_sig(il_ancom_O, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "O", save_name = "tax", save = save)
il_f_sig <- create_venn_for_sig(il_ancom_F, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "F", save_name = "tax", save = save)
il_g_sig <- create_venn_for_sig(il_ancom_G, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "G", save_name = "tax", save = save)
il_s_sig <- create_venn_for_sig(il_ancom_S, gtdbtk_tax_rel_abd_filtered, selected_matrix = "ileal digesta",
                                selected_rank = "S", save_name = "tax", save = save)
il_low_sig <- create_venn_for_sig(il_ancom_low, gtdbtk_rel_abd_filtered, selected_matrix = "ileal digesta",
                                  selected_rank = "low", save_name = "tax", save = save)

fa_p_sig <- create_venn_for_sig(fa_ancom_P, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "P", save_name = "tax", save = save)
fa_c_sig <- create_venn_for_sig(fa_ancom_C, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "C", save_name = "tax", save = save)
fa_o_sig <- create_venn_for_sig(fa_ancom_O, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "O", save_name = "tax", save = save)
fa_f_sig <- create_venn_for_sig(fa_ancom_F, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "F", save_name = "tax", save = save)
fa_g_sig <- create_venn_for_sig(fa_ancom_G, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "G", save_name = "tax", save = save)
fa_s_sig <- create_venn_for_sig(fa_ancom_S, gtdbtk_tax_rel_abd_filtered, selected_matrix = "faeces",
                                selected_rank = "S", save_name = "tax", save = save)
fa_low_sig <- create_venn_for_sig(fa_ancom_low, gtdbtk_rel_abd_filtered, selected_matrix = "faeces",
                                  selected_rank = "low", save_name = "tax", save = save)

# individual taxa plots

il_s_sig_median <- il_s_sig %>%
  group_by(name) %>%
  summarise(rel_abd = median(rel_abd))

for (i in 1:length(unique(il_g_sig$name))) {
  taxa <- unique(il_g_sig$name)[i]
  create_plot_for_taxon(output_object = il_ancom_G, meta = meta, df_rel_abd = gtdbtk_tax_rel_abd_filtered,
                        selected_rank = "G", selected_matrix = "ileal digesta", selected_taxon = taxa)
}

for (i in 1:length(unique(il_s_sig$name))) {
  taxa <- unique(il_s_sig$name)[i]
  create_plot_for_taxon(output_object = il_ancom_S, meta = meta, df_rel_abd = gtdbtk_tax_rel_abd_filtered,
                        selected_rank = "S", selected_matrix = "ileal digesta", selected_taxon = taxa)
}

gtdbtk_rel_abd_filtered_name <- dplyr::rename(gtdbtk_rel_abd_filtered, name = bin) # tweak for loop function

for (i in 1:length(unique(il_low_sig$bin))) {
  taxa <- unique(il_low_sig$bin)[i]
  create_plot_for_taxon(output_object = il_ancom_low, meta = meta, df_rel_abd = gtdbtk_rel_abd_filtered_name,
                        selected_rank = "low", selected_matrix = "ileal digesta", selected_taxon = taxa)
}

fa_s_sig_median <- fa_s_sig %>%
  group_by(name) %>%
  summarise(rel_abd = median(rel_abd))

for (i in 1:length(unique(fa_s_sig$name))) {
  taxa <- unique(fa_s_sig$name)[i]
  create_plot_for_taxon(output_object = fa_ancom_S, meta = meta, df_rel_abd = gtdbtk_tax_rel_abd_filtered,
                        selected_rank = "S", selected_matrix = "faeces", selected_taxon = taxa)
}

# differential abundance of functions

il_eggnog <- perform_edger_and_plot(eggnog_reads_filtered, selected_matrix = "ileum", save = save,
                                    abundance_column = "reads", save_name = "eggnog_bins")

fa_eggnog <- perform_edger_and_plot(eggnog_reads_filtered,selected_matrix = "faeces", save = save,
                                    abundance_column = "reads", save_name = "eggnog_bins")

il_eggnog_func <- add_functions(results_object = il_eggnog, functions_object = eggnog, join_by = "gene") # previously join by seed_ortholog
il_eggnog_kegg <- transform_to_function(il_eggnog_func, function_name = "kegg_ko")
il_eggnog_cog <- transform_to_function(il_eggnog_func, function_name = "cog_accession")

enrich_kegg(il_eggnog_kegg, save_name = "54_enrichment_eggnog_kegg_bins_ileum", save = save)

fa_eggnog_func <- add_functions(results_object = fa_eggnog, functions_object = eggnog, join_by = "gene") # previously join by seed_ortholog
fa_eggnog_kegg <- transform_to_function(fa_eggnog_func, function_name = "kegg_ko")
fa_eggnog_cog <- transform_to_function(fa_eggnog_func, function_name = "cog_accession")

# plot origin of 

# differential abundance of keggs

il_kegg <- perform_edger_and_plot(kegg_reads_filtered, selected_matrix = "ileum", save = save,
                                  abundance_column = "reads", save_name = "kegg_bins")

enrich_kegg(il_kegg, save_name = "54_enrichment_kegg_bins_ileum", save = save)
enrich_mkegg(il_kegg, save_name = "54_enrichment_mkegg_bins_ileum", save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "map02010", function_type = "kegg_pathway",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "map02060", function_type = "kegg_pathway",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "map00620", function_type = "kegg_pathway",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "M00116", function_type = "kegg_module",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "M00125", function_type = "kegg_module",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "M00028", function_type = "kegg_module",
                     region = "ileal digesta", taxa_level = "G")


plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "K07640", function_type = "kegg_ko",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "K12452", function_type = "kegg_ko",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "K01995", function_type = "kegg_ko",
                     region = "ileal digesta", taxa_level = "S")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "K02770", function_type = "kegg_ko",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_filter = "K19226", function_type = "kegg_ko",
                     region = "ileal digesta", taxa_level = "G")



fa_kegg <- perform_edger_and_plot(kegg_reads_filtered, selected_matrix = "faeces", save = save,
                                  abundance_column = "reads", save_name = "kegg_bins")

enrich_kegg(fa_kegg, save_name = "54_enrichment_kegg_bins_faeces", save = save)
enrich_mkegg(fa_kegg, save_name = "54_enrichment_mkegg_bins_faeces", save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K10111",
                     region = "faeces", taxa_level = "S")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K05952",
                     region = "faeces", taxa_level = "S")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K02720",
                     region = "faeces", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K05775",
                     region = "faeces", taxa_level = "G")

# differential abundance of  gos

il_go <- perform_edger_and_plot(go_reads_filtered, selected_matrix = "ileum", save = save,
                                abundance_column = "reads", save_name = "go_bins")

fa_go <- perform_edger_and_plot(go_reads_filtered, selected_matrix = "faeces", save = save,
                                abundance_column = "reads", save_name = "go_bins")

# differential abundance of COGs

il_cog <- perform_edger_and_plot(cog_reads_filtered, selected_matrix = "ileum", save = save,
                                 abundance_column = "reads", save_name = "cog_bins")

enrich_cog(il_cog, save_name = "54_enrichment_cog_bins_ileum", save = save)

fa_cog <- perform_edger_and_plot(cog_reads_filtered, selected_matrix = "faeces", save = save,
                                 abundance_column = "reads", save_name = "cog_bins")

enrich_cog(fa_cog, save_name = "54_enrichment_cog_bins_faeces", save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cog_accession", function_filter = "COG1444",
                     region = "faeces", taxa_level = "S")

# differential abundance of  cazys

il_cazy <- perform_edger_and_plot(cazy_reads_filtered, selected_matrix = "ileum", save = save,
                                  abundance_column = "reads", save_name = "cazy_bins")

fa_cazy <- perform_edger_and_plot(cazy_reads_filtered, selected_matrix = "faeces", save = save,
                                  abundance_column = "reads", save_name = "cazy_bins") # no significant

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cazy2", function_filter = "CBM91",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cazy2", function_filter = "CE5",
                     region = "faeces", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cazy2", function_filter = "GH124",
                     region = "faeces", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cazy2", function_filter = "CE5",
                     region = "faeces", taxa_level = "G")

# save significant taxs/functions

il_eggnog_sig <- create_venn_for_sig(il_eggnog, eggnog_rel_abd_filtered, selected_matrix = "ileal digesta",
                                     save_name = "eggnog", save = save)
fa_eggnog_sig <- create_venn_for_sig(fa_eggnog, eggnog_rel_abd_filtered, selected_matrix = "faeces",
                                     save_name = "eggnog", save = save)

il_kegg_sig <- create_venn_for_sig(il_kegg, kegg_rel_abd_filtered, selected_matrix = "ileal digesta",
                                   save_name = "kegg", save = save)
fa_kegg_sig <- create_venn_for_sig(fa_kegg, kegg_rel_abd_filtered, selected_matrix = "faeces",
                                   save_name = "kegg", save = save)

il_go_sig <- create_venn_for_sig(il_go, go_rel_abd_filtered, selected_matrix = "ileal digesta",
                                 save_name = "go", save = save)
fa_go_sig <- create_venn_for_sig(fa_go, go_rel_abd_filtered, selected_matrix = "faeces",
                                 save_name = "go", save = save)

il_cog_sig <- create_venn_for_sig(il_cog, cog_rel_abd_filtered, selected_matrix = "ileal digesta",
                                  save_name = "cog", save = save)
fa_cog_sig <- create_venn_for_sig(fa_cog, cog_rel_abd_filtered, selected_matrix = "faeces",
                                  save_name = "cog", save = save)

il_cazy_sig <- create_venn_for_sig(il_cazy, cazy_rel_abd_filtered, selected_matrix = "ileal digesta",
                                   save_name = "cazy", save = save)
fa_cazy_sig <- create_venn_for_sig(fa_cazy, cazy_rel_abd_filtered, selected_matrix = "faeces",
                                   save_name = "cazy", save = save)

# annotate keggs

kegg_fa_sig_annotated <- annotate_keggs(unique(fa_kegg_sig$kegg_ko))

fa_kegg_annotated <- add_functions(fa_kegg, functions_object = kegg_fa_sig_annotated, join_by = "kegg_ko")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K05775",
                     region = "faeces", taxa_level = "G")

# create heatmaps for functions

create_heatmap_from_edger(il_kegg, il_kegg_sig, heatmap_y = "kegg_ko", save = save,
                          save_name = "54_heatmap_kegg_ileum")
create_heatmap_from_edger(fa_kegg, fa_kegg_sig, heatmap_y = "kegg_ko", save = save,
                          save_name = "54_heatmap_kegg_faeces")

create_heatmap_from_edger(il_go, il_go_sig, heatmap_y = "go", save = save,
                          save_name = "54_heatmap_go_ileum")
create_heatmap_from_edger(fa_go, fa_go_sig, heatmap_y = "go", save = save,
                          save_name = "54_heatmap_go_faeces")

create_heatmap_from_edger(il_cog, il_cog_sig, heatmap_y = "cog_accession", save = save,
                          save_name = "54_heatmap_cog_ileum")

create_heatmap_from_edger(fa_cog, fa_cog_sig, heatmap_y = "cog_accession", save = save,
                          save_name = "34_heatmap_cog_faeces")

create_heatmap_from_edger(il_cazy, il_cazy_sig, heatmap_y = "cazy2", save = save,
                          save_name = "54_heatmap_cazy_ileum", top = 30)
create_heatmap_from_edger(fa_cazy, fa_cazy_sig, heatmap_y = "cazy2", save = save,
                          save_name = "54_heatmap_cazy_faeces")


