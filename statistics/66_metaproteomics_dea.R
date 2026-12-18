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

# load proteins file with intensity

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") 
proteins_norm_imp_rel_abd <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS")

host_kegg_norm_imp <- readRDS("clean/6_gut_host_kegg_long_norm_imp_intensity_filtered.RDS") 
host_kegg_norm_imp_rel_abd <- readRDS("clean/6_gut_host_kegg_long_norm_imp_rel_abd_filtered.RDS") 

host_go_norm_imp <- readRDS("clean/6_gut_host_go_long_norm_imp_intensity_filtered.RDS") 
host_go_norm_imp_rel_abd <- readRDS("clean/6_gut_host_go_long_norm_imp_rel_abd_filtered.RDS")

kegg_norm_imp <- readRDS("clean/6_gut_kegg_long_norm_imp_intensity_filtered.RDS") 
kegg_norm_imp_rel_abd <- readRDS("clean/6_gut_kegg_long_norm_imp_rel_abd_filtered.RDS") 

go_norm_imp <- readRDS("clean/6_gut_go_long_norm_imp_intensity_filtered.RDS") 
go_norm_imp_rel_abd <- readRDS("clean/6_gut_go_long_norm_imp_rel_abd_filtered.RDS") 

cog_norm_imp <- readRDS("clean/6_gut_cog_long_norm_imp_intensity_filtered.RDS") 
cog_norm_imp_rel_abd <- readRDS("clean/6_gut_cog_long_norm_imp_rel_abd_filtered.RDS") 

cazy_norm_imp <- readRDS("clean/6_gut_cazy_long_norm_imp_intensity_filtered.RDS") 
cazy_norm_imp_rel_abd <- readRDS("clean/6_gut_cazy_long_norm_imp_rel_abd_filtered.RDS")

# combined func tax file

func_tax_combined <- readRDS("clean/6_gut_function_taxa_combined_long_norm_imp_rel_abd_filtered.RDS")

# load function files to merge
functions <- readRDS("clean/6_gut_functions_long_raw.RDS") %>%
  mutate(cog_cat_name = str_c(cog_category, cog_name, sep = " - "))

host_functions <- readRDS("clean/6_gut_host_functions_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()

feed_functions <- readRDS("clean/6_gut_feed_functions_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()

# taxonomy file to assign proteins

taxonomy <- readRDS("clean/6_gut_taxa_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()

# split protein datasets

proteins_host <- proteins_norm_imp %>%
  filter(origin == "pig")
proteins_micro <- proteins_norm_imp %>%
  filter(origin == "micro")
proteins_feed <- proteins_norm_imp %>%
  filter(origin %in% c("pea", "rape", "barley", "wheat"))
proteins_pea <- proteins_norm_imp %>%
  filter(origin == "pea")

# try barplots

proteins_host_rel_abd <- proteins_norm_imp_rel_abd %>%
  filter(origin == "pig") %>%
  recalculate_rel_abd()
proteins_micro_rel_abd <- proteins_norm_imp_rel_abd %>%
  filter(origin == "micro") %>%
  recalculate_rel_abd()
proteins_feed_rel_abd <- proteins_norm_imp_rel_abd %>%
  filter(origin %in% c("soy", "pea", "rape", "barley", "wheat")) %>%
  recalculate_rel_abd()
proteins_pea_rel_abd <- proteins_norm_imp_rel_abd %>%
  filter(origin %in% c("pea")) %>%
  recalculate_rel_abd()

# for host proteins

taxa_barplot_from_ktable(dplyr::select(proteins_host_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "ileal digesta", title = "Host proteins ileum",
                         save_name = "66_barplot_host_proteins_ileum", save = save)

taxa_barplot_from_ktable(dplyr::select(proteins_host_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "faeces", title = "Host proteins faeces",
                         save_name = "66_barplot_host_proteins_faeces", save = save, threshold = 0.8)

# for microbial proteins

taxa_barplot_from_ktable(dplyr::select(proteins_micro_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "ileal digesta", title = "Microbial proteins ileum",
                         save_name = "66_barplot_micro_proteins_ileum", save = save, threshold = 0.4)

taxa_barplot_from_ktable(dplyr::select(proteins_micro_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "faeces", title = "Microbial proteins faeces",
                         save_name = "66_barplot_micro_proteins_faeces", save = save, threshold = 0.3)

# for feed proteins

taxa_barplot_from_ktable(dplyr::select(proteins_feed_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "ileal digesta", title = "Feed proteins ileum",
                         save_name = "66_barplot_feed_proteins_ileum", save = save, threshold = 1.8)

taxa_barplot_from_ktable(dplyr::select(proteins_feed_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "faeces", title = "Feed proteins faeces",
                         save_name = "66_barplot_feed_proteins_faeces", save = save, threshold = 1.3)

# for pea proteins

taxa_barplot_from_ktable(dplyr::select(proteins_pea_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "ileal digesta", title = "Pea proteins ileum",
                         save_name = "66_barplot_pea_proteins_ileum", save = save, threshold = 2)

taxa_barplot_from_ktable(dplyr::select(proteins_pea_rel_abd, name = proteinid, sampleid, rel_abd),meta = meta,
                         selected_rank = "low", selected_matrix = "faeces", title = "Pea proteins faeces",
                         save_name = "66_barplot_pea_proteins_faeces", save = save, threshold = 2)

# perform analysis


proteins_micro_il_results <- perform_edger_and_plot(proteins_micro, selected_matrix = "ileum", save = save,
                                                    abundance_column = "intensity", save_name = "proteingroups_micro")

proteins_micro_fa_results <- perform_edger_and_plot(proteins_micro, selected_matrix = "faeces", save = save,
                                                    abundance_column = "intensity", save_name = "proteingroups_micro")

proteins_host_il_results <- perform_edger_and_plot(proteins_host, selected_matrix = "ileum", save = save,
                                                   abundance_column = "intensity", save_name = "proteingroups_host")

proteins_host_fa_results <- perform_edger_and_plot(proteins_host, selected_matrix = "faeces", save = save,
                                                   abundance_column = "intensity", save_name = "proteingroups_host")

proteins_feed_il_results <- perform_edger_and_plot(proteins_feed, selected_matrix = "ileum", save = save,
                                                   abundance_column = "intensity", save_name = "proteingroups_feed")

proteins_feed_fa_results <- perform_edger_and_plot(proteins_feed, selected_matrix = "faeces", save = save,
                                                   abundance_column = "intensity", save_name = "proteingroups_feed")

proteins_pea_il_results <- perform_edger_and_plot(proteins_pea, selected_matrix = "ileum", save = save,
                                                  abundance_column = "intensity", save_name = "proteingroups_pea")

proteins_pea_fa_results <- perform_edger_and_plot(proteins_pea, selected_matrix = "faeces", save = save,
                                                  abundance_column = "intensity", save_name = "proteingroups_pea")

kegg_il_results <- perform_edger_and_plot(kegg_norm_imp, selected_matrix = "ileum", save = save,
                                          abundance_column = "intensity", save_name = "kegg_micro")

kegg_fa_results <- perform_edger_and_plot(kegg_norm_imp, selected_matrix = "faeces", save = save,
                                          abundance_column = "intensity", save_name = "kegg_micro")

go_il_results <- perform_edger_and_plot(go_norm_imp, selected_matrix = "ileum", save = save,
                                        abundance_column = "intensity", save_name = "go_micro")

# go_fa_results <- perform_edger_and_plot(go_norm_imp, selected_matrix = "faeces", save = save,
#                                         abundance_column = "intensity", save_name = "go_micro") # no sig at all

cog_il_results <- perform_edger_and_plot(cog_norm_imp, selected_matrix = "ileum", save = save,
                                         abundance_column = "intensity", save_name = "cog_micro")

cog_fa_results <- perform_edger_and_plot(cog_norm_imp, selected_matrix = "faeces", save = save,
                                         abundance_column = "intensity", save_name = "cog_micro")

cazy_il_results <- perform_edger_and_plot(cazy_norm_imp, selected_matrix = "ileum", save = save,
                                          abundance_column = "intensity", save_name = "cazy_micro")

# cazy_fa_results <- perform_edger_and_plot(cazy_norm_imp, selected_matrix = "faeces", save = save,
#                                           abundance_column = "intensity", save_name = "cazy_micro") # no sig at all

kegg_host_il_results <- perform_edger_and_plot(host_kegg_norm_imp, selected_matrix = "ileum", save = save,
                                               abundance_column = "intensity", save_name = "kegg_host")

kegg_host_fa_results <- perform_edger_and_plot(host_kegg_norm_imp, selected_matrix = "faeces", save = save,
                                               abundance_column = "intensity", save_name = "kegg_host")

go_host_il_results <- perform_edger_and_plot(host_go_norm_imp, selected_matrix = "ileum", save = save,
                                             abundance_column = "intensity", save_name = "go_host")

go_host_fa_results <- perform_edger_and_plot(host_go_norm_imp, selected_matrix = "faeces", save = save,
                                             abundance_column = "intensity", save_name = "go_host")


#add to micro proteins
proteins_micro_il_results <- add_functions(proteins_micro_il_results, functions, join_by = "proteinid")
proteins_micro_fa_results <- add_functions(proteins_micro_fa_results, functions, join_by = "proteinid")

#add taxonomy to micro proteins
proteins_micro_il_results <- add_taxonomy(proteins_micro_il_results, taxonomy, join_by = "bin")
proteins_micro_fa_results <- add_taxonomy(proteins_micro_fa_results, taxonomy, join_by = "bin")

# add functional annotation to result lists

# add to host proteins
proteins_host_il_results <- add_functions(proteins_host_il_results, host_functions, join_by = "proteinid")
proteins_host_fa_results <- add_functions(proteins_host_fa_results, host_functions, join_by = "proteinid")

# add to feed proteins 

proteins_feed_il_results <- add_functions(proteins_feed_il_results, feed_functions, join_by = "proteinid")
proteins_feed_fa_results <- add_functions(proteins_feed_fa_results, feed_functions, join_by = "proteinid")

# add to pea proteins

proteins_pea_il_results <- add_functions(proteins_pea_il_results, feed_functions, join_by = "proteinid")
proteins_pea_fa_results <- add_functions(proteins_pea_fa_results, feed_functions, join_by = "proteinid")

# plot number of significant proteins per genera 

proteins_micro_il_taxa <- create_taxa_count_plot_from_edger(proteins_micro_il_results)
save_big("66_proteingroups_micro_ileum_taxa_count")

proteins_micro_fa_taxa <- create_taxa_count_plot_from_edger(proteins_micro_fa_results)
save_big("66_proteingroups_micro_faeces_taxa_count")

filtered_results <- all_results %>%
  filter(sig == "sig") %>%
  mutate(direction = ifelse(logFC > 0, 1, -1)) %>%
  group_by(contrast, direction, G) %>%
  summarise(count = length(G), .groups = "drop") %>%
  mutate(count = direction * count)

ggplot(filtered_results, aes(x = count, y = G, )) +
  geom_bar(stat = "identity") +
  facet_wrap(~contrast, ncol = 3)

# apply it to feed proteins for feedstuff origin

proteins_feed_il_origin <- create_taxa_count_plot_from_edger(proteins_feed_il_results, group_column = "organism")

proteins_feed_fa_origin <- create_taxa_count_plot_from_edger(proteins_feed_fa_results, group_column = "organism")

# plot feed proteins with origin

for (i in 1:length(proteins_feed_il_results)) {
  if (i == 1) {
    all_results <- proteins_feed_il_results[[i]][["table_sig"]] 
  } else { # from second iteration onwards combine previous tables with latest table
    all_results <- rbind(all_results, proteins_feed_il_results[[i]][["table_sig"]])
  }
}

all_results <- all_results %>%
  left_join(dplyr::select(proteins_feed, proteinid, origin) %>% distinct(), by = "proteinid") %>%
  mutate(origin = ifelse(sig == "not sig", " not sig", origin))

ggplot(all_results, aes(x = logFC, y = -log10(PValue), color = origin, size = sig)) +
  geom_point(show.legend = T) +
  facet_wrap(~contrast, ncol = 3) +
  scale_color_manual(values = c("grey20", colors[1:(length(unique(all_results$origin))-1)])) +
  scale_size_manual(values = c(0.1,1)) +
  labs(x = "log2 fold change", y = "-log10 P-value")

save_big("66_proteingroups_feed_ileum_origin")

#faeces
for (i in 1:length(proteins_feed_fa_results)) {
  if (i == 1) {
    all_results <- proteins_feed_fa_results[[i]][["table_sig"]] 
  } else { # from second iteration onwards combine previous tables with latest table
    all_results <- rbind(all_results, proteins_feed_fa_results[[i]][["table_sig"]])
  }
}

all_results <- all_results %>%
  left_join(dplyr::select(proteins_feed, proteinid, origin) %>% distinct(), by = "proteinid") %>%
  mutate(origin = ifelse(sig == "not sig", " not sig", origin))

ggplot(all_results, aes(x = logFC, y = -log10(PValue), color = origin, size = sig)) +
  geom_point(show.legend = T) +
  facet_wrap(~contrast, ncol = 3) +
  scale_color_manual(values = c("grey20", colors[1:(length(unique(all_results$origin))-1)])) +
  scale_size_manual(values = c(0.1,1)) +
  labs(x = "log2 fold change", y = "-log10 P-value")

save_big("66_proteingroups_feed_faeces_origin")

# plot microbial proteins with taxonomic origin

for (i in 1:length(proteins_micro_il_results)) {
  if (i == 1) {
    all_results <- proteins_micro_il_results[[i]][["table_sig"]] 
  } else { # from second iteration onwards combine previous tables with latest table
    all_results <- rbind(all_results, proteins_micro_il_results[[i]][["table_sig"]])
  }
}

all_results <- all_results %>%
  mutate(`F` = ifelse(sig == "not sig", " not sig", `F`))

ggplot(all_results, aes(x = logFC, y = -log10(PValue), color = `F`, size = sig)) +
  geom_point(show.legend = T) +
  facet_wrap(~contrast, ncol = 3) +
  scale_color_manual(values = c("grey20", colors[1:(length(unique(all_results$`F`))-1)])) +
  scale_size_manual(values = c(0.1,1)) +
  labs(x = "log2 fold change", y = "-log10 P-value")

save_big("66_proteingroups_micro_ileum_origin")

# faeces

for (i in 1:length(proteins_micro_fa_results)) {
  if (i == 1) {
    all_results <- proteins_micro_fa_results[[i]][["table_sig"]] 
  } else { # from second iteration onwards combine previous tables with latest table
    all_results <- rbind(all_results, proteins_micro_fa_results[[i]][["table_sig"]])
  }
}

all_results <- all_results %>%
  mutate(`F` = ifelse(sig == "not sig", " not sig", `F`))

ggplot(all_results, aes(x = logFC, y = -log10(PValue), color = `F`, size = sig)) +
  geom_point(show.legend = T) +
  facet_wrap(~contrast, ncol = 3) +
  scale_color_manual(values = c("grey20", colors[1:(length(unique(all_results$`F`))-1)])) +
  scale_size_manual(values = c(0.1,1)) +
  labs(x = "log2 fold change", y = "-log10 P-value")

save_big("66_proteingroups_micro_faeces_origin")


# create venn diagramms and save files for correlation

proteins_micro_il_sig <- create_venn_for_sig(proteins_micro_il_results, proteins_norm_imp_rel_abd, 
                                             selected_matrix = "ileal digesta", save_name = "proteins_micro", 
                                             save = save)

proteins_micro_il_sig_g <- proteins_micro_il_sig %>%
  mutate(bin = proteinid) %>%
  separate(bin, into = "bin", sep = "_") %>%
  left_join(taxonomy, by = "bin") %>%
  dplyr::select(-c(sampleid, rel_abd)) %>%
  distinct() %>%
  group_by(G) %>%
  summarise(n = length(G), .groups = "drop")

proteins_micro_fa_sig <- create_venn_for_sig(proteins_micro_fa_results, proteins_norm_imp_rel_abd, 
                                             selected_matrix = "faeces", save_name = "proteins_micro", 
                                             save = save)

proteins_micro_fa_sig_g <- proteins_micro_fa_sig %>%
  mutate(bin = proteinid) %>%
  separate(bin, into = "bin", sep = "_") %>%
  left_join(taxonomy, by = "bin") %>%
  dplyr::select(-c(sampleid, rel_abd)) %>%
  distinct() %>%
  group_by(G) %>%
  summarise(n = length(G), .groups = "drop")

proteins_host_il_sig <- create_venn_for_sig(proteins_host_il_results, proteins_norm_imp_rel_abd, 
                                            selected_matrix = "ileal digesta", save_name = "proteins_host", 
                                            save = save)
proteins_host_fa_sig <- create_venn_for_sig(proteins_host_fa_results, proteins_norm_imp_rel_abd, 
                                            selected_matrix = "faeces", save_name = "proteins_host", 
                                            save = save)

proteins_feed_il_sig <- create_venn_for_sig(proteins_feed_il_results, proteins_norm_imp_rel_abd, 
                                            selected_matrix = "ileal digesta", save_name = "proteins_feed", 
                                            save = save)
proteins_feed_fa_sig <- create_venn_for_sig(proteins_feed_fa_results, proteins_norm_imp_rel_abd, 
                                            selected_matrix = "faeces", save_name = "proteins_feed", 
                                            save = save)

proteins_pea_il_sig <- create_venn_for_sig(proteins_pea_il_results, proteins_norm_imp_rel_abd, 
                                           selected_matrix = "ileal digesta", save_name = "proteins_feed", 
                                           save = save)
proteins_pea_fa_sig <- create_venn_for_sig(proteins_pea_fa_results, proteins_norm_imp_rel_abd, 
                                           selected_matrix = "faeces", save_name = "proteins_feed", 
                                           save = save)

kegg_il_sig <- create_venn_for_sig(kegg_il_results, kegg_norm_imp_rel_abd, 
                                   selected_matrix = "ileal digesta", save_name = "kegg", save = save)
kegg_fa_sig <- create_venn_for_sig(kegg_fa_results, kegg_norm_imp_rel_abd, 
                                   selected_matrix = "faeces", save_name = "kegg", save = save)

go_il_sig <- create_venn_for_sig(go_il_results, go_norm_imp_rel_abd,
                                 selected_matrix = "ileal digesta", save_name = "go", save = save)
# go_fa_sig <- create_venn_for_sig(go_fa_results, go_norm_imp_rel_abd,
#                                  selected_matrix = "faeces", save_name = "go", save = save) 

cog_il_sig <- create_venn_for_sig(cog_il_results, cog_norm_imp_rel_abd,
                                  selected_matrix = "ileal digesta", save_name = "cog", save = save)
cog_fa_sig <- create_venn_for_sig(cog_fa_results, cog_norm_imp_rel_abd,
                                  selected_matrix = "faeces", save_name = "cog", save = save)

cazy_il_sig <- create_venn_for_sig(cazy_il_results, cazy_norm_imp_rel_abd,
                                  selected_matrix = "ileal digesta", save_name = "cazy", save = save)
# cazy_fa_sig <- create_venn_for_sig(cazy_fa_results, cazy_norm_imp_rel_abd,
#                                    selected_matrix = "faeces", save_name = "cazy", save = save)

host_kegg_il_sig <- create_venn_for_sig(kegg_host_il_results, host_kegg_norm_imp_rel_abd,
                                        selected_matrix = "ileal digesta", save_name = "host_kegg", save = save)
host_kegg_fa_sig <- create_venn_for_sig(kegg_host_fa_results, host_kegg_norm_imp_rel_abd,
                                        selected_matrix = "faeces", save_name = "host_kegg", save = save)

host_go_il_sig <- create_venn_for_sig(go_host_il_results, host_go_norm_imp_rel_abd,
                                      selected_matrix = "ileal digesta", save_name = "host_go", save = save)
host_go_fa_sig <- create_venn_for_sig(go_host_fa_results, host_go_norm_imp_rel_abd,
                                      selected_matrix = "faeces", save_name = "host_go", save = save)


# add kegg annotations to results object

kegg_il_sig_annotated <- annotate_keggs(unique(kegg_il_sig$kegg_ko))
kegg_fa_sig_annotated <- annotate_keggs(unique(kegg_fa_sig$kegg_ko))

kegg_il_results_annotated <- add_functions(kegg_il_results, kegg_il_sig_annotated, join_by = "kegg_ko")
kegg_fa_results_annotated <- add_functions(kegg_fa_results, kegg_fa_sig_annotated, join_by = "kegg_ko")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K00003",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K16076",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K05896",
                     region = "ileal digesta", taxa_level = "G")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K02071",
                     region = "faeces", taxa_level = "G")

# identify sig KOs shared between comparisons

kegg_il_sig_filtered <- create_venn_for_sig(kegg_il_results, kegg_norm_imp_rel_abd, return_venn = T,
                                            selected_matrix = "ileal digesta", save_name = "kegg", save = save) %>%
  filter(`diet3-diet1` == 1,
         `diet3-diet2` == 1,
         `diet4-diet1` == 1,
         `diet4-diet2` == 1) %>%
  left_join(kegg_il_sig_annotated, by = "kegg_ko")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K01478",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K00611",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K00926",
                     region = "ileal digesta", taxa_level = "G")

kegg_il_sig_filtered <- create_venn_for_sig(kegg_il_results, kegg_norm_imp_rel_abd, return_venn = T,
                                            selected_matrix = "ileal digesta", save_name = "kegg", save = save) %>%
  filter(`diet3-diet1` == 1,
         `diet3-diet2` == 1) %>%
  left_join(kegg_il_sig_annotated, by = "kegg_ko")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K04077",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K13993",
                     region = "ileal digesta", taxa_level = "G")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K03695",
                     region = "ileal digesta", taxa_level = "G")

# identify proteins changed by all fermented diets

proteins_micro_il_sig_filtered <- create_venn_for_sig(proteins_micro_il_results, proteins_micro_rel_abd, return_venn = T,
                                            selected_matrix = "ileal digesta", save_name = "kegg", save = save) %>%
  filter(`diet3-diet1` == 1 | `diet3-diet2` == 1 | `diet4-diet1` == 1 | `diet4-diet2` == 1) %>%
  filter(str_detect(proteinid, "MGYGPF11641|MGYGPF1022")) %>%
  left_join(functions, by = "proteinid")

## enrichment analysis

#host

proteins_host_il_results_kegg <- transform_to_function(proteins_host_il_results, function_name = "kegg_ko")
proteins_host_il_results_go <- transform_to_function(proteins_host_il_results, function_name = "gos")

proteins_host_fa_results_kegg <- transform_to_function(proteins_host_fa_results, function_name = "kegg_ko")
proteins_host_fa_results_go <- transform_to_function(proteins_host_fa_results, function_name = "gos")

# micro

proteins_micro_il_results_kegg <- transform_to_function(proteins_micro_il_results, function_name = "kegg_ko")
proteins_micro_il_results_cog <- transform_to_function(proteins_micro_il_results, function_name = "cog_accession")

proteins_micro_fa_results_kegg <- transform_to_function(proteins_micro_fa_results, function_name = "kegg_ko")
proteins_micro_fa_results_cog <- transform_to_function(proteins_micro_fa_results, function_name = "cog_accession")

# pea

proteins_pea_il_results_kegg <- transform_to_function(proteins_pea_il_results, function_name = "kegg_ko")
proteins_pea_fa_results_kegg <- transform_to_function(proteins_pea_fa_results, function_name = "kegg_ko")

# KEGG

x <- enrich_kegg(kegg_il_results, save_name = "66_enrich_kegg_ileum", save = save)
enrich_kegg(kegg_fa_results, save_name = "66_enrich_kegg_faeces", save = save)

enrich_kegg(proteins_micro_il_results_kegg, save_name = "66_enrich_kegg_proteingroups_ileum", save = save)
enrich_kegg(proteins_micro_fa_results_kegg, save_name = "66_enrich_kegg_proteingroups_faeces", save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_pathway_entry", function_filter = "map00500",
                     region = "ileal digesta")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K02358",
                     region = "ileal digesta")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K01962",
                     region = "ileal digesta")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K04077",
                     region = "ileal digesta")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K03553",
                     region = "ileal digesta")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_pathway_entry", function_filter = "map00500",
                     region = "faeces")
plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K10124",
                     region = "faeces")


# kegg module enrichment

enrich_mkegg(proteins_micro_il_results_kegg, save_name = "66_enrich_mkegg_proteingroups_ileum", save = save)
enrich_mkegg(proteins_micro_fa_results_kegg, save_name = "66_enrich_mkegg_proteingroups_faeces", save = save)

enrich_mkegg(kegg_il_results, save_name = "66_enrich_mkegg_ileum", save = save)
enrich_mkegg(kegg_fa_results, save_name = "66_enrich_mkegg_faeces", save = save)

#COG

enrich_cog(cog_il_results, save_name = "66_enrichment_cog_ileum", save = save) 
enrich_cog(cog_fa_results, save_name = "66_enrichment_cog_faeces", save = save)

enrich_cog(proteins_micro_il_results_cog, save_name = "66_enrichment_cog_proteingroups_ileum", save = save)
enrich_cog(proteins_micro_fa_results_cog, save_name = "66_enrichment_cog_proteingroups_faeces", save = save)

# Host enrichment analysis

# kegg

enrich_kegg_host(kegg_host_il_results, save_name = "66_enrichment_kegg_host_ileum", save = save)
enrich_kegg_host(kegg_host_fa_results, save_name = "66_enrichment_kegg_host_faeces", save = save)

enrich_kegg_host(proteins_host_il_results_kegg, save_name = "66_enrichment_kegg_host_proteingroups_ileum", save = save)
enrich_kegg_host(proteins_host_fa_results_kegg, save_name = "66_enrichment_kegg_host_proteingroups_faeces", save = save)

# go

enrich_go_host(go_host_il_results, save_name = "66_enrichment_go_host_ileum", save = save)
enrich_go_host(go_host_fa_results, save_name = "66_enrichment_go_host_faeces", save = save)

enrich_go_host(proteins_host_il_results_go, save_name = "66_enrichment_go_host_proteingroups_ileum", save = save)
enrich_go_host(proteins_host_fa_results_go, save_name = "66_enrichment_go_host_proteingroups_faeces", save = save)

# Pea enrichment analysis

enrich_kegg_host(proteins_pea_il_results_kegg, save_name = "66_enrichment_kegg_pea_proteingroups_ileum", organism = "psat", save = save)
enrich_kegg_host(proteins_pea_fa_results_kegg, save_name = "66_enrichment_kegg_pea_proteingroups_faeces", organism = "psat", save = save)

# add ssc: for host keggs in results object
add_ssc <- function(results_object) {
  for (i in 1:length(results_object)) {
    results_object[[i]][["table_sig"]] <- results_object[[i]][["table_sig"]] %>%
      mutate(kegg_ko = str_c("ssc:", kegg_ko))
  }
  return(results_object)
}

kegg_host_il_results <- add_ssc(kegg_host_il_results)
kegg_host_fa_results <- add_ssc(kegg_host_fa_results)

# enrichment analysis for specific taxa with microbial proteingroups output

filter_taxa_from_edger <- function(edger_results, taxa_filter) {
  for (i in 1:length(edger_results)) {
    table_filtered <- edger_results[[i]][["table_sig"]] %>%
      filter(G == taxa_filter)
    
    edger_results[[i]][["table_sig"]] <- table_filtered
  }
  return(edger_results)
}

proteins_micro_il_results_Prevotella <- filter_taxa_from_edger(proteins_micro_il_results, taxa_filter = "Prevotella")
proteins_micro_il_results_Prevotella_kegg <- transform_to_function(proteins_micro_il_results_Prevotella, 
                                                                   function_name = "kegg_ko")
enrich_kegg(proteins_micro_il_results_Prevotella_kegg, save = save)
proteins_micro_il_sig_Prevotella <- create_venn_for_sig(proteins_micro_il_results_Prevotella, proteins_norm_imp_rel_abd, 
                                            selected_matrix = "ileal digesta", save_name = "proteins_micro_Prevotella", 
                                            save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "ileal digesta", function_filter = "K21573")
plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "ileal digesta", function_filter = "K02557")
plot_protein_abundance(proteins_micro_rel_abd, region = "ileal digesta", protein = "MGYGPF303118_00240")
plot_protein_abundance(proteins_micro_rel_abd, region = "ileal digesta", protein = "MGYGPF307183_01364")

proteins_micro_il_results_Bifidobacterium <- filter_taxa_from_edger(proteins_micro_il_results, taxa_filter = "Bifidobacterium")
proteins_micro_il_results_Bifidobacterium_kegg <- transform_to_function(proteins_micro_il_results_Bifidobacterium, 
                                                                   function_name = "kegg_ko")
enrich_kegg(proteins_micro_il_results_Bifidobacterium_kegg, save = save)
proteins_micro_il_sig_Bifidobacterium <- create_venn_for_sig(proteins_micro_il_results_Bifidobacterium,
                                                             proteins_norm_imp_rel_abd, 
                                                        selected_matrix = "ileal digesta", 
                                                        save_name = "proteins_micro_Bifidobacterium", 
                                                        save = save)

plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "ileal digesta", function_filter = "K01187")
plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "ileal digesta", function_filter = "K09903")


proteins_micro_il_results_Lactobacillus <- filter_taxa_from_edger(proteins_micro_il_results, taxa_filter = "Lactobacillus")
proteins_micro_il_results_Lactobacillus_kegg <- transform_to_function(proteins_micro_il_results_Lactobacillus, 
                                                                        function_name = "kegg_ko")
enrich_kegg(proteins_micro_il_results_Lactobacillus_kegg, save = save)
proteins_micro_il_sig_Lactobacillus <- create_venn_for_sig(proteins_micro_il_results_Lactobacillus,
                                                             proteins_norm_imp_rel_abd, 
                                                             selected_matrix = "ileal digesta", 
                                                             save_name = "proteins_micro_Lactobacillus", 
                                                             save = save) %>%
  left_join(functions, by = "proteinid")

plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "ileal digesta", function_filter = "K04043")
plot_protein_abundance(proteins_micro_rel_abd, region = "ileal digesta", protein = "MGYG000301563_01551")


proteins_micro_fa_results_Prevotella <- filter_taxa_from_edger(proteins_micro_fa_results, taxa_filter = "Prevotella")
proteins_micro_fa_results_Prevotella_kegg <- transform_to_function(proteins_micro_fa_results_Prevotella, 
                                                                        function_name = "kegg_ko")
enrich_kegg(proteins_micro_fa_results_Prevotella_kegg, save = save)
proteins_micro_fa_sig_Prevotella <- create_venn_for_sig(proteins_micro_fa_results_Prevotella,
                                                           proteins_norm_imp_rel_abd, 
                                                           selected_matrix = "faeces", 
                                                           save_name = "proteins_micro_Prevotella", 
                                                           save = save) %>%
  left_join(functions, by = "proteinid")

create_heatmap_from_edger(proteins_micro_fa_results_Prevotella, proteins_micro_fa_sig_Prevotella, top = 30, save = F,
                          heatmap_y = "proteinid")

plot_func_tax_origin(func_taxa_df = func_tax_combined, region = "faeces", function_filter = "K21573")
plot_protein_abundance(proteins_micro_rel_abd, region = "faeces", protein = "MGYGPF30293_01362")

# create heatmap of differentially abundant host proteins

create_heatmap_from_edger(proteins_pea_il_results, proteins_pea_il_sig, feed_functions, top = 20, save = F)

create_heatmap_from_edger(proteins_pea_fa_results, proteins_pea_fa_sig, feed_functions, top = 20, save = F)

create_heatmap_from_edger(proteins_feed_il_results, proteins_feed_il_sig, heatmap_y = "proteinid", top = 20, save = F)

create_heatmap_from_edger(proteins_feed_fa_results, proteins_feed_fa_sig, heatmap_y = "proteinid", top = 20, save = F)

create_heatmap_from_edger(proteins_host_il_results, proteins_host_il_sig, host_functions, top = 20, save = F)

create_heatmap_from_edger(proteins_host_fa_results, proteins_host_fa_sig, host_functions, top = 20, save = F)

create_heatmap_from_edger(kegg_host_il_results, host_kegg_il_sig %>% mutate(kegg_ko = str_c("ssc:", kegg_ko)),
                          function_df = "annotate_keggs", save = save,
                          save_name = "66_heatmap_kegg_host_ileum")

create_heatmap_from_edger(kegg_host_fa_results, host_kegg_fa_sig %>% mutate(kegg_ko = str_c("ssc:", kegg_ko)), 
                          function_df = "annotate_keggs", save = save,
                          save_name = "66_heatmap_kegg_host_faeces")

create_heatmap_from_edger(cazy_il_results, cazy_il_sig, heatmap_y = "cazy2", save = F)

create_heatmap_from_edger(results_object = kegg_il_results, sig_df = kegg_il_sig, 
                          function_df = kegg_il_sig_annotated %>% dplyr::rename(protein_names = name), 
                          top = 70, save = F)

create_heatmap_from_edger(kegg_fa_results, kegg_fa_sig, function_df = "annotate_keggs", top = 20, save = F)

create_heatmap_from_edger(go_il_results, go_il_sig, heatmap_y = "go", save = F)

create_heatmap_from_edger(cog_il_results, cog_il_sig, heatmap_y = "cog_cat_name", functions, save = F)

create_heatmap_from_edger(cog_fa_results, cog_fa_sig, heatmap_y = "cog_cat_name", functions, save = F)

create_heatmap_from_edger(proteins_micro_il_results, proteins_micro_il_sig, 
                          top = 30, heatmap_y = "proteinid", save = F)

create_heatmap_from_edger(proteins_micro_fa_results, proteins_micro_fa_sig, 
                          top = 30, heatmap_y = "proteinid", save = F)

# plot protein origin

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "cazy2", function_filter = "GH29",
                     region = "ileal digesta", taxa_level = "G")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K02071",
                     region = "ileal digesta", taxa_level = "G")

plot_func_tax_origin(func_taxa_df = func_tax_combined, function_type = "kegg_ko", function_filter = "K02071",
                     region = "faeces", taxa_level = "G")

plot_protein_abundance(proteins_host_rel_abd, region = "ileal digesta", protein = "F1SB42_PIG")

plot_protein_abundance(proteins_host_rel_abd, region = "faeces", protein = "A0A4X1TI83_PIG")

plot_protein_abundance(host_kegg_norm_imp_rel_abd, region = "ileal digesta", protein = "396998")

plot_protein_abundance(host_kegg_norm_imp_rel_abd, region = "faeces", protein = "100511607")

