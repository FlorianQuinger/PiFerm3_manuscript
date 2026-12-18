library(here)
library(FEAST)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

#save switch
#save = TRUE
save = FALSE

# load meta

meta <- readRDS("clean/meta1.RDS")

# load data

functions_fe <- readRDS("clean/6_ferment_functions_long_raw.RDS") %>%
  dplyr::select(-ec_id2)

functions <- readRDS("clean/6_gut_functions_long_raw.RDS")

taxonomy <- readRDS("clean/6_gut_taxa_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()

taxonomy_fe <- readRDS("clean/6_ferment_taxa_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()
 
functions_combined <- rbind(functions, functions_fe) %>%
  distinct()

proteins_raw_rel_abd_fe <- readRDS("clean/6_ferment_proteins_long_raw_rel_abd.RDS") %>%
  filter(sampleid != "409") %>%
  mutate(sample_type = "ferment")

proteins_raw_rel_abd_il <- readRDS("clean/6_gut_proteins_long_raw_rel_abd.RDS") %>%
  filter_ileum() %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  mutate(sample_type = ifelse(diet %in% c("3", "4"), "ileal digesta fermented", "ileal digesta unfermented")) %>%
  filter(diet %in% c("3", "4")) %>% # only fermented diets
  dplyr::select(-diet)

proteins_raw_rel_abd <- rbind(proteins_raw_rel_abd_fe, proteins_raw_rel_abd_il)

proteins_norm_imp_rel_abd_fe <- readRDS("clean/6_ferment_proteins_long_norm_imp_rel_abd_filtered.RDS") %>%
  filter(sampleid != "409") %>%
  mutate(sample_type = "ferment")

proteins_norm_imp_intensity_fe <- readRDS("clean/6_ferment_proteins_long_norm_imp_intensity_filtered.RDS") %>%
  filter(sampleid != "409") %>%
  mutate(sample_type = "ferment")

proteins_norm_imp_rel_abd_il <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS") %>%
  filter_ileum() %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  mutate(sample_type = ifelse(diet %in% c("3", "4"), "ileal digesta fermented", "ileal digesta unfermented")) %>%
  filter(diet %in% c("3", "4")) %>% # only fermented diets
  dplyr::select(-diet)

proteins_norm_imp_intensity_il <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") %>%
  filter_ileum() %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  mutate(sample_type = ifelse(diet %in% c("3", "4"), "ileal digesta fermented", "ileal digesta unfermented")) %>%
  filter(diet %in% c("3", "4")) %>% # only fermented diets
  dplyr::select(-diet)

proteins_norm_imp_rel_abd <- rbind(proteins_norm_imp_rel_abd_fe, proteins_norm_imp_rel_abd_il)

proteins_norm_imp_intensity <- rbind(proteins_norm_imp_intensity_fe, proteins_norm_imp_intensity_il)

# filter microbial proteins

proteins_micro_rel_abd_unaggregated <- proteins_norm_imp_rel_abd %>%
  filter(origin == "micro") %>%
  recalculate_rel_abd()

proteins_micro_intensity <- proteins_norm_imp_intensity %>%
  filter(origin == "micro")

# aggregate all samples

proteins_micro_rel_abd <- proteins_micro_rel_abd_unaggregated %>%
  group_by(sample_type, proteinid) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop") %>%
  left_join(functions_combined, by = "proteinid")

# C. kimchii

# number of proteins detected in ferment and ileal digesta

Ckimchi_proteins_raw <- proteins_raw_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF11641")) %>%
  filter(rel_abd > 0) %>%
  group_by(sample_type, sampleid) %>%
  summarise(protein_no = length(rel_abd), .groups = "drop")

ggplot(Ckimchi_proteins_raw, aes(x = sample_type, y = protein_no)) +
  geom_boxplot() +
  geom_quasirandom()

# abundance of proteins in ileal digesta and ferment

Ckimchi_abundance <- proteins_norm_imp_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF11641")) %>%
  group_by(sample_type, sampleid) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop")

ggplot(Ckimchi_abundance, aes(x = sample_type, y = rel_abd)) +
  geom_boxplot() +
  geom_quasirandom()

# protein annotations

Ckimchi_proteins <- proteins_micro_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF11641")) %>%
  #filter(proteinid != "MGYGPF11641_00067") %>%
  mutate(sampleid = sample_type) %>%
  recalculate_rel_abd()

Ckimchi_proteins %>% 
  dplyr::rename(name = protein_name) %>%
  aggregate_low_abundant_taxa(threshold = .5) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# Venn diagram

Ckimchi_venn <- Ckimchi_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1)) %>%
  left_join(functions_combined, by = "proteinid")

save_venn(Ckimchi_venn[,c(2,3)])

# plot separate barplots for those proteins

Ckimchi_proteins_venn <- Ckimchi_proteins %>%
  mutate(abundance = case_when(
    proteinid %in% filter(Ckimchi_venn, ferment == 1 & `ileal digesta fermented` == 0)$proteinid ~ "ferment",
    proteinid %in% filter(Ckimchi_venn, ferment == 1 & `ileal digesta fermented` == 1)$proteinid ~ "both",
    proteinid %in% filter(Ckimchi_venn, ferment == 0 & `ileal digesta fermented` == 1)$proteinid ~ "ileal digesta",
    .default = "none"
  )) %>%
  mutate(abundance = factor(abundance, levels = c("ferment", "both", "ileal digesta"))) 

Ckimchi_proteins_venn %>%
  group_by(protein_name, abundance, sample_type) %>%
  summarise(rel_abd = sum(rel_abd)) %>%
  mutate(mean = mean(rel_abd)) %>%
  ungroup() %>%
  mutate(protein_name = ifelse(mean < 0.5, "other", protein_name)) %>%
  group_by(protein_name, abundance, sample_type) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop") %>%
  mutate(protein_name = factor(protein_name, levels = c(unique(protein_name)[-which(unique(protein_name)=="other")], "other"))) %>%
  ggplot(aes(x = sample_type, y = rel_abd, fill = protein_name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  facet_wrap(~abundance) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# combined venn and barplot

Ckimchi_venn2 <- Ckimchi_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1)) %>%
  mutate(set = case_when(ferment == 1 & `ileal digesta fermented` == 1 ~ "both",
                         ferment == 1 & `ileal digesta fermented` == 0 ~ "ferment",
                         ferment == 0 & `ileal digesta fermented` == 1 ~ "ileal digesta")) %>%
  group_by(set) %>%
  summarise(count = length(set), .groups = "drop")

Ckimchi_proteins_venn2 <- Ckimchi_proteins %>%
  mutate(abundance = case_when(
    proteinid %in% filter(Ckimchi_venn, ferment == 1 & `ileal digesta fermented` == 0)$proteinid ~ "ferment",
    proteinid %in% filter(Ckimchi_venn, ferment == 1 & `ileal digesta fermented` == 1)$proteinid ~ "both",
    proteinid %in% filter(Ckimchi_venn, ferment == 0 & `ileal digesta fermented` == 1)$proteinid ~ "ileal digesta",
    .default = "none"
  )) %>%
  mutate(abundance = factor(abundance, levels = c("ferment", "both", "ileal digesta"))) %>%
  mutate(type = case_when(sample_type == "ferment" & abundance == "ferment" ~ "only ferment",
                          sample_type == "ferment" & abundance == "both" ~ "ferment (both)",
                          sample_type == "ileal digesta fermented" & abundance == "both" ~ "ileal digesta (both)",
                          sample_type == "ileal digesta fermented" & abundance == "ileal digesta" ~ "only ileal digesta")) %>%
  mutate(type = factor(type, levels = c("only ferment", "ferment (both)", "ileal digesta (both)", "only ileal digesta"))) %>%
  group_by(protein_name, type) %>%
  summarise(rel_abd = sum(rel_abd)) %>%
  mutate(mean = mean(rel_abd)) %>%
  ungroup() %>%
  mutate(protein_name = ifelse(mean < 0.5, "other", protein_name)) %>%
  group_by(protein_name, type) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop") %>%
  mutate(protein_name = factor(protein_name, levels = c(unique(protein_name)[-which(unique(protein_name)=="other")], "other")))

bar <- ggplot(Ckimchi_proteins_venn2, aes(x = type, y = rel_abd, fill = protein_name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank())

venn <- ggplot() +
  geom_circle(aes(x0 = 1.5, y0 = 0, r = 1.5), fill = "#33a02c", alpha = .5) +
  geom_circle(aes(x0 = 2.5, y0 = 0, r = 1.5), fill = "#e31a1c", alpha = .5) +
  annotate(geom = "text", x = 0.5, y = 0, label = Ckimchi_venn2$count[2], family = "arial") +
  annotate(geom = "text", x = 2, y = 0, label = Ckimchi_venn2$count[1], family = "arial") +
  annotate(geom = "text", x = 3.5, y = 0, label = Ckimchi_venn2$count[3], family = "arial") +
  annotate(geom = "text", x = 1, y = -2, label = "ferment", family = "arial") +
  annotate(geom = "text", x = 3, y = -2, label = "ileal digesta", family = "arial") +
  scale_x_continuous(limits = c(0,4), expand = c(0,0)) +
  scale_y_continuous() +
  theme_void()

bar / venn +
  plot_layout(heights = c(10,2) , guides = "collect")

# correlate abundances of proteins in ileal digesta and ferments

Ckimchi_proteins_cor <- Ckimchi_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd, protein_name, cog_category) %>%
  group_by(proteinid) %>%
  filter(length(proteinid) == 2) %>%
  ungroup() %>%
  pivot_wider(names_from = sample_type, values_from = rel_abd)

ggplot(Ckimchi_proteins_cor, aes(x = `ileal digesta fermented`, y = ferment, color = cog_category)) +
  geom_point(size = 5) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = colors)

cor.test(Ckimchi_proteins_cor$`ileal digesta fermented`, Ckimchi_proteins_cor$ferment)

# cog categories

Ckimchi_cog_cat <- Ckimchi_proteins %>%
  calculate_cog_cat_abundance(abundance_column = "rel_abd") %>%
  #recalculate_rel_abd() %>%
  left_join(cog_cat_table, by = "cog_category")

Ckimchi_cog_cat %>% 
  dplyr::rename(name = description) %>%
  aggregate_low_abundant_taxa(threshold = .5) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# cog accessions

Ckimchi_cog <- Ckimchi_proteins %>%
  calculate_cog_abundance(abundance_column = "rel_abd") %>%
  recalculate_rel_abd()

Ckimchi_cog %>% 
  dplyr::rename(name = cog_accession) %>%
  aggregate_low_abundant_taxa() %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# kegg

Ckimchi_kegg <- Ckimchi_proteins %>%
  calculate_kegg_abundance(abundance_column = "rel_abd") %>%
  recalculate_rel_abd()

Ckimchi_kegg_aggregated <- Ckimchi_kegg %>% 
  dplyr::rename(name = kegg_ko) %>%
  aggregate_low_abundant_taxa(threshold = 0.5) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

Ckimchi_kegg_aggregated_annotated <- annotate_keggs(unique(Ckimchi_kegg_aggregated$name))

Ckimchi_kegg_annotated <- Ckimchi_kegg_aggregated %>%
  left_join(Ckimchi_kegg_aggregated_annotated, by = c("name" = "kegg_ko"))

ggplot(Ckimchi_kegg_annotated, aes(x = sampleid, y = rel_abd, fill = name.y)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# kegg for heat shock proteins
  
Ckimchi_kegg_annotated <- annotate_keggs(unique(Ckimchi_kegg$kegg_ko))

Ckimchi_hsp_aggregated <- Ckimchi_kegg %>%
  filter(kegg_ko %in% c("K03704", filter(Ckimchi_kegg_annotated, str_detect(brite, "3110"))$kegg_ko)) %>%
  mutate(name = kegg_ko) %>%
  aggregate_low_abundant_taxa(threshold = 0)

Ckimchi_hsp_annotated <- Ckimchi_hsp_aggregated %>%
  left_join(Ckimchi_kegg_annotated, by = c("name" = "kegg_ko"))

ggplot(Ckimchi_hsp_annotated, aes(x = sampleid, y = rel_abd, fill = name.y)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

save_big("69_barplot_Ckimchi_hsp")


# W. confusa

# number of proteins detected in ferment and ileal digesta

Wconfusa_proteins_raw <- proteins_raw_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF1022")) %>%
  filter(rel_abd > 0) %>%
  group_by(sample_type, sampleid) %>%
  summarise(protein_no = length(rel_abd), .groups = "drop")

ggplot(Wconfusa_proteins_raw, aes(x = sample_type, y = protein_no)) +
  geom_boxplot() +
  geom_quasirandom()

# abundance of proteins in ileal digesta and ferment

Wconfusa_abundance <- proteins_norm_imp_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF1022")) %>%
  group_by(sample_type, sampleid) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop")

ggplot(Wconfusa_abundance, aes(x = sample_type, y = rel_abd)) +
  geom_boxplot() +
  geom_quasirandom()

# protein annotations

Wconfusa_proteins <- proteins_micro_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF1022")) %>%
  mutate(sampleid = sample_type) %>%
  recalculate_rel_abd()

Wconfusa_proteins %>% 
  dplyr::rename(name = protein_name) %>%
  aggregate_low_abundant_taxa(threshold = .5) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# Venn diagram

Wconfusa_venn <- Wconfusa_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1)) %>%
  left_join(functions_combined, by = "proteinid")

save_venn(Wconfusa_venn[,c(2,3)])

# plot separate barplots for those proteins

Wconfusa_proteins_venn <- Wconfusa_proteins %>%
  mutate(abundance = case_when(
    proteinid %in% filter(Wconfusa_venn, ferment == 1 & `ileal digesta fermented` == 0)$proteinid ~ "ferment",
    proteinid %in% filter(Wconfusa_venn, ferment == 1 & `ileal digesta fermented` == 1)$proteinid ~ "both",
    proteinid %in% filter(Wconfusa_venn, ferment == 0 & `ileal digesta fermented` == 1)$proteinid ~ "ileal digesta",
    .default = "none"
  )) %>%
  mutate(abundance = factor(abundance, levels = c("ferment", "both", "ileal digesta"))) 

Wconfusa_proteins_venn %>%
  group_by(protein_name, abundance, sample_type) %>%
  summarise(rel_abd = sum(rel_abd)) %>%
  mutate(mean = mean(rel_abd)) %>%
  ungroup() %>%
  mutate(protein_name = ifelse(mean < 1, "other", protein_name)) %>%
  group_by(protein_name, abundance, sample_type) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop") %>%
  mutate(protein_name = factor(protein_name, levels = c(unique(protein_name)[-which(unique(protein_name)=="other")], "other"))) %>%
  ggplot(aes(x = sample_type, y = rel_abd, fill = protein_name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  facet_wrap(~abundance) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# correlate abundances of proteins in ileal digesta and ferments

Wconfusa_proteins_cor <- Wconfusa_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd, protein_name, cog_category) %>%
  group_by(proteinid) %>%
  filter(length(proteinid) == 2) %>%
  ungroup() %>%
  pivot_wider(names_from = sample_type, values_from = rel_abd)

ggplot(Wconfusa_proteins_cor, aes(x = `ileal digesta fermented`, y = ferment, colour = cog_category)) +
  geom_point(size = 5) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = colors)

cor.test(Wconfusa_proteins_cor$`ileal digesta fermented`, Wconfusa_proteins_cor$ferment)

# cog categories

Wconfusa_cog_cat <- Wconfusa_proteins %>%
  calculate_cog_cat_abundance(abundance_column = "rel_abd") %>%
  #recalculate_rel_abd() %>%
  left_join(cog_cat_table, by = "cog_category")

Wconfusa_cog_cat %>% 
  dplyr::rename(name = description) %>%
  aggregate_low_abundant_taxa() %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# cog accessions

Wconfusa_cog <- Wconfusa_proteins %>%
  calculate_cog_abundance(abundance_column = "rel_abd") %>%
  recalculate_rel_abd()

Wconfusa_cog %>% 
  dplyr::rename(name = cog_accession) %>%
  aggregate_low_abundant_taxa() %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other"))) %>%
  ggplot(aes(x = sampleid, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# kegg

Wconfusa_kegg <- Wconfusa_proteins %>%
  calculate_kegg_abundance(abundance_column = "rel_abd") %>%
  recalculate_rel_abd()

Wconfusa_kegg_aggregated <- Wconfusa_kegg %>% 
  dplyr::rename(name = kegg_ko) %>%
  aggregate_low_abundant_taxa(threshold = 0.5) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

Wconfusa_kegg_aggregated_annotated <- annotate_keggs(unique(Wconfusa_kegg_aggregated$name))

Wconfusa_kegg_annotated <- Wconfusa_kegg_aggregated %>%
  left_join(Wconfusa_kegg_aggregated_annotated, by = c("name" = "kegg_ko"))

ggplot(Wconfusa_kegg_annotated, aes(x = sampleid, y = rel_abd, fill = name.y)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

# kegg for HSPs

Wconfusa_kegg_annotated <- annotate_keggs(unique(Wconfusa_kegg$kegg_ko))

Wconfusa_hsp_aggregated <- Wconfusa_kegg %>%
  filter(kegg_ko %in% c("K03704", filter(Wconfusa_kegg_annotated, str_detect(brite, "3110"))$kegg_ko)) %>%
  mutate(name = kegg_ko) %>%
  aggregate_low_abundant_taxa(threshold = 0)

Wconfusa_hsp_annotated <- Wconfusa_hsp_aggregated %>%
  left_join(Wconfusa_kegg_annotated, by = c("name" = "kegg_ko"))

ggplot(Wconfusa_hsp_annotated, aes(x = sampleid, y = rel_abd, fill = name.y)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30))

save_big("69_barplot_Wconfusa_hsp")



# correlate ferment origin taxa in ileal digesta

taxonomy_norm_imp_intensity <- readRDS("clean/6_gut_taxonomy_long_norm_imp_intensity_filtered.RDS")

taxonomy_norm_imp_rel_abd <- readRDS("clean/6_gut_taxonomy_long_norm_imp_rel_abd_filtered.RDS") 

il_ancom_G <- perform_ancombc_and_plot(ktable = taxonomy_norm_imp_intensity, meta = meta, selected_rank = "G", 
                                       selected_matrix = "ileal digesta")

ferment_origin <- intersect(intersect(
  il_ancom_G$res_pair_list$`diet4-diet1` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon),
  il_ancom_G$res_pair_list$`diet3-diet1` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon)
), taxonomy_fe$G)

ferment_associated <- intersect(
  il_ancom_G$res_pair_list$`diet4-diet1` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon),
  il_ancom_G$res_pair_list$`diet3-diet1` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon)
)

taxa_il_ferment_ass <- taxonomy_norm_imp_rel_abd %>%
  filter_ktable(meta = meta, selected_rank = "G", selected_matrix = "ileal digesta") %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  filter(diet %in% c("3", "4")) %>% # only fermented diets
  dplyr::select(-diet) %>%
  filter(name %in% ferment_associated) %>%
  pivot_wider(names_from = "name", values_from = "rel_abd")

correlate_sym(df = taxa_il_ferment_ass)

ferment_associated2 <- ferment_associated[-which(ferment_associated %in% c("CAG-349", "Enterococcus_B", "Aphodomonas"))]

taxa_il_ferment_ass2 <- taxonomy_norm_imp_rel_abd %>%
  filter_ktable(meta = meta, selected_rank = "G", selected_matrix = "ileal digesta") %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  filter(diet %in% c("3", "4")) %>% # only fermented diets
  dplyr::select(-diet) %>%
  filter(name %in% ferment_associated2)

# Source tracking with feast

meta_feast1 <- meta %>% 
  filter(diet %in% c("1","3","4") & matrix %in% c("ileal digesta", "ferment")) %>%
  mutate(SourceSink = ifelse(matrix == "ileal digesta", "Sink", "Source"),
         SourceSink = ifelse(diet == "1", "Source", SourceSink),
         id = str_c(period, diet)) %>%
  dplyr::select(SampleID = sampleid, Env = matrix, SourceSink, id, animal) %>%
  mutate(Env = ifelse(SourceSink == "Source" & Env == "ileal digesta", "ileal microbiome", Env))

meta_feast2 <- meta_feast1 %>%
  filter(Env == "ferment") %>%
  dplyr::select(-animal) %>% #assign animals according to id
  left_join(meta_feast1 %>% filter(SourceSink == "Sink") %>% dplyr::select(id, animal), by = "id")

# meta_feast2.2 <- meta_feast1 %>%
#   filter(Env == "ileal microbiome") %>%
#   dplyr::select(-id) %>% # assign ids according to animal
#   left_join(meta_feast1 %>% filter(SourceSink == "Sink") %>% dplyr::select(id, animal), by = "animal")

meta_feast3 <- rbind(meta_feast1 %>% filter(SourceSink == "Sink"), meta_feast2) %>%
  mutate(id = str_c(id, animal),
         new_sampleid = str_c(SampleID, id))

meta_feast <- meta_feast3 %>%
  dplyr::select(SampleID = new_sampleid, Env, SourceSink, id) %>%
  column_to_rownames("SampleID")

# use protein level data

proteins_micro_il <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") %>%
  filter(origin == "micro") %>%
  filter(sampleid %in% meta_feast3$SampleID) %>%
  left_join(meta_feast3 %>% dplyr::select(SampleID, new_sampleid), by = c("sampleid" = "SampleID")) %>%
  dplyr::select(proteinid, sampleid = new_sampleid, intensity)

proteins_micro_fe <- readRDS("clean/6_ferment_proteins_long_norm_imp_intensity_filtered.RDS") %>%
  filter(sampleid != "409") %>%
  filter(origin == "micro") %>%
  filter(sampleid %in% meta_feast3$SampleID) %>%
  left_join(meta_feast3 %>% dplyr::select(SampleID, new_sampleid), by = c("sampleid" = "SampleID")) %>%
  dplyr::select(proteinid, sampleid = new_sampleid, intensity)

proteins_micro_combined <- rbind(proteins_micro_il, proteins_micro_fe) %>%
  pivot_wider(names_from = sampleid, values_from = intensity) %>%
  pivot_longer(-proteinid, names_to = "sampleid", values_to = "intensity") %>%
  mutate(intensity = ifelse(is.na(intensity), 0, intensity),
         intensity = as.integer(intensity/10e1)) %>% # divide due to maximum number for integer
  pivot_wider(names_from = sampleid, values_from = intensity) %>%
  column_to_rownames("proteinid") %>%
  as.matrix() %>% t() # colnames are sampleids

feast_out <- FEAST(C = proteins_micro_combined, metadata = meta_feast, different_sources_flag = 1, 
                   dir_path = getwd(), outfile = "temp/69_feast_il_prot")

feast_txt <- read.delim("temp/69_feast_il_prot_source_contributions_matrix.txt", header = T, row.names = 1)

meta_prot_source <- feast_txt %>%
  as_tibble(rownames = "sampleid") %>% 
  pivot_longer(-c(sampleid, Unknown), names_to = "x", values_to = "ferment") %>%
  filter(!is.na(ferment)) %>%
  mutate(sampleid = str_extract(sampleid, "[0-9]{3}")) %>%
  dplyr::select(-x)

source_prot_st <- meta_prot_source %>%
  left_join(dplyr::select(meta, sampleid, diet, animal, period, sampling_time), by = "sampleid") %>%

ggplot(source_prot_st, aes(x = sampling_time, y = ferment)) +
  geom_point(size = 3, aes(color = diet)) +
  geom_smooth() +
  scale_x_continuous(limits = c(0.5,3.5)) +
  scale_color_manual(values = colors)

rbind(add_column(source_st, origin = "taxa"), add_column(source_prot_st, origin = "protein")) %>%
  ggplot(aes(x = origin, y = ferment)) +
  geom_boxplot() +
  geom_quasirandom()

