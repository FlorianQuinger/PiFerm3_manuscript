library(here)
library(venn)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

# load meta

dry_matter <- read_tsv("data/dry_matter.txt") %>%
  mutate(sampleid = as.character(sampleid))

meta <- readRDS("clean/meta1.RDS") %>%
  left_join(dry_matter, by = "sampleid")

# load nmr files

nmr_ileum_dm <- readRDS("clean/7_nmr_ileum_dm.RDS") 
nmr_faeces_dm <- readRDS("clean/7_nmr_faeces_dm.RDS")

# saveswitch

save = FALSE
# save = TRUE

# prepare dfs for analysis function

il_dm <- prepare_metabolomics(nmr_ileum_dm)
fa_dm <- prepare_metabolomics(nmr_faeces_dm)


# dry_matter

il_dm <- meta %>%
  filter_ileum() %>%
  dplyr::select(sampleid, response = dry_matter) %>%
  prepare_metabolomics()

il_dm_out <- combined_comparison(il_dm, transformation = "test")
plot_pairwise(filtered_df = il_dm, output = il_dm_out, selected_response = "dry_matter")

fa_dm <- meta %>%
  filter_faeces() %>%
  dplyr::select(sampleid, response = dry_matter) %>%
  prepare_metabolomics()

fa_dm_out <- combined_comparison(fa_dm, transformation = "none")
plot_pairwise(filtered_df = fa_dm, output = fa_dm_out, selected_response = "dry_matter")

# ph
il_ph <- meta %>%
  filter(matrix == "ileal digesta") %>%
  dplyr::select(sampleid, response = ph) %>%
  prepare_metabolomics()

il_ph_out <- combined_comparison(il_ph, transformation = "test") 
plot_pairwise(filtered_df = il_ph, output = il_ph_out, selected_response = "ph")
save_big("72_result_ileum_ph")
il_ph_table <- create_results_table(il_ph, il_ph_out, response_name = "pH ileum", digits = 2)

fa_ph <- meta %>%
  filter(matrix == "faeces") %>%
  dplyr::select(sampleid, response = ph) %>%
  prepare_metabolomics()

fa_ph_out <- combined_comparison(fa_ph, transformation = "test") # effect of treatment on ph -> batch effects of etoh
create_results_plot(fa_ph, fa_ph_out, "pH faeces", y_axis = "pH")
save_big("72_result_faeces_ph")
fa_ph_table <- create_results_table(fa_ph, fa_ph_out, response_name = "pH feces", digits = 2)

ph_table <- inner_join(il_ph_table, fa_ph_table, by = "diet")

write_tsv(ph_table, "tables/72_ph.txt")

# comparison of ileal digesta

il_dm_table <- loop_comparison_metabolomics(il_dm, y_axis = "mmol/kg DM", table_title = "NMR ileum DM", 
                                                     save_name = "ileum_dm", save = save)
write_tsv(il_dm_table, "tables/72_metabolomics_ileum_dm.txt")

# comparison of faeces

fa_dm_table <- loop_comparison_metabolomics(fa_dm, y_axis = "mmol/kg DM", table_title = "NMR faeces DM", 
                                                   save_name = "faeces_dm", save = save)
write_tsv(fa_dm_table, "tables/72_metabolomics_faeces_dm.txt")

