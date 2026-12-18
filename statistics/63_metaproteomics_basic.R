library(here)
library(venn)

source(here("50_omics_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

# load meta

meta <- readRDS("clean/meta1.RDS")

# load summary file

summary_long <- readRDS("clean/6_gut_summary_long.RDS") %>%
  filter(!parameter == "ms/ms") %>%
  left_join(dplyr::select(meta, sampleid, matrix, animal, period, diet), by = "sampleid") %>%
  mutate(parameter = case_when(parameter == "ms/ms_identified" ~ "MS identified",
                               parameter == "ms/ms_identified_[%]" ~ "MS identified %",
                               parameter == "peptide_sequences_identified" ~ "Peptides"))

# load raw protein file 

proteins <- readRDS("clean/6_gut_proteins_long_raw_intensity.RDS")

proteins_rel_abd <- readRDS("clean/6_gut_proteins_long_raw_rel_abd.RDS")

proteins_ferment <- readRDS("clean/6_ferment_proteins_long_raw_intensity.RDS")

# functions file for joining

functions <- readRDS("clean/6_gut_functions_long_raw.RDS") %>%
  mutate(cog_cat_name = str_c(cog_category, cog_name, sep = " - "))

# plot

ggplot(summary_long, aes(x = sampleid, y = value, fill = matrix)) +
  geom_bar(stat = "identity", show.legend = F) +
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  facet_grid(rows = vars(parameter), scales = "free_y") +
  labs(y = "") +
  scale_fill_manual(values = c("grey50", "grey70")) + 
  theme(axis.text.x = element_text(size = 8))

save_big("63_ms_summary_bar")

# plot as boxplots

ggplot(summary_long, aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = value)) +
  geom_violin(draw_quantiles = c(0.5), fill = "snow2") +
  geom_quasirandom(aes(shape = diet, color = animal), width = 0.3, size = 2) +
  #geom_jitter(aes(shape = period, color = diet), width = 0.3, size = 2) +
  facet_wrap(~parameter, scales = "free_y") +
  scale_color_manual(values = colors) +
  labs(x = "", y = "") + 
  scale_x_discrete(guide = guide_axis(angle = 30))


save_big("63_ms_summary_violin")

# plot number of proteingroups per sample

proteingroups_per_sample <- proteins %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  group_by(sampleid) %>%
  summarize(abu = sum(abu)) %>%
  left_join(meta, by = "sampleid")

ggplot(proteingroups_per_sample, aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = abu)) +
  geom_boxplot() +
  geom_jitter(width = 0.3, size = 2) +
  labs(x = "matrix", y = "number of protein groups", title = "Number of protein groups quantified")

save_big("63_proteingroups_boxplot")

# venn diagrams of protein groups

proteins_venn <- proteins %>%
  left_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  group_by(matrix, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, matrix, abu) %>%
  pivot_wider(names_from = matrix, values_from = abu) %>%
  mutate(faeces = ifelse(is.na(faeces), 0, faeces),
         `ileal digesta` = ifelse(is.na(`ileal digesta`), 0, `ileal digesta`)) %>% # account for missing proteinids in different matrices
  dplyr::select(-proteinid) 

jpeg(filename = paste0("plots/", "63_proteingroups_venn", ".jpeg"), width = 7.7, height = 7.7, unit="cm", res = 1000)
venn(proteins_venn, 
     zcolor = colors,
     ilabels = "counts",
     ilcs = 0.6,
     sncs = 0.8,
     box = FALSE)
dev.off()

# include fermented pea

proteins_venn_gut_ferment <- rbind(proteins, proteins_ferment) %>%
  left_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  group_by(matrix, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, matrix, abu) %>%
  pivot_wider(names_from = matrix, values_from = abu) %>%
  mutate(faeces = ifelse(is.na(faeces), 0, faeces),
         `ileal digesta` = ifelse(is.na(`ileal digesta`), 0, `ileal digesta`),
         ferment = ifelse(is.na(ferment), 0, ferment)) %>% # account for missing proteinids in different matrices
  dplyr::select(-proteinid) 

jpeg(filename = paste0("plots/", "63_proteingroups_venn_gut_ferment", ".jpeg"), width = 7.7, height = 7.7, unit="cm", res = 1000)
venn(proteins_venn_gut_ferment, 
     zcolor = colors,
     ilabels = "counts",
     ilcs = 0.6,
     sncs = 0.8,
     box = FALSE)
dev.off()

# shared proteins between ferment and ileal digesta and faeces

proteins_venn_gut_ferment <- rbind(proteins, proteins_ferment) %>%
  left_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  group_by(matrix, origin, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, origin, matrix, abu) %>%
  pivot_wider(names_from = matrix, values_from = abu) %>%
  mutate(faeces = ifelse(is.na(faeces), 0, faeces),
         `ileal digesta` = ifelse(is.na(`ileal digesta`), 0, `ileal digesta`),
         ferment = ifelse(is.na(ferment), 0, ferment)) %>%
  mutate(sum_abu = faeces + `ileal digesta` + ferment) %>%
  filter(sum_abu == 3)

ggplot(proteins_venn_gut_ferment, aes(fill = origin, x = 1)) +
  geom_bar(stat = "count")

# venn diagrams of proteins on a diet level# venn diagrams of proteins on a diet level# venn diagrams of proteins on a diet level

proteins_venn_il <- proteins %>%
  left_join(dplyr::select(meta, sampleid, matrix, diet), by = "sampleid") %>%
  filter(matrix == "ileal digesta") %>%
  group_by(diet, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, diet, abu) %>%
  pivot_wider(names_from = diet, values_from = abu) %>%
  dplyr::select(-proteinid)

jpeg(filename = paste0("plots/", "63_proteingroups_venn_il", ".jpeg"), width = 7.7, height = 7.7, unit="cm", res = 1000)
venn(proteins_venn_il, 
     zcolor = colors,
     ilabels = "counts",
     ilcs = 0.6,
     sncs = 0.8,
     box = FALSE)
dev.off() 

proteins_venn_fa <- proteins %>%
  left_join(dplyr::select(meta, sampleid, matrix, diet), by = "sampleid") %>%
  filter(matrix == "faeces") %>%
  group_by(diet, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, diet, abu) %>%
  pivot_wider(names_from = diet, values_from = abu) %>%
  #left_join(functions, by = "proteinid")
  dplyr::select(-proteinid)

jpeg(filename = paste0("plots/", "63_proteingroups_venn_fa", ".jpeg"), width = 7.7, height = 7.7, unit="cm", res = 1000)
venn(proteins_venn_fa, 
     zcolor = colors,
     ilabels = "counts",
     ilcs = 0.6,
     sncs = 0.8,
     box = FALSE)
dev.off()

# proteins from ileal digesta, that only appear in diets 3 and 4

proteins_venn_il <- proteins %>%
  left_join(dplyr::select(meta, sampleid, matrix, diet), by = "sampleid") %>%
  filter(matrix == "ileal digesta") %>%
  group_by(diet, proteinid) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(proteinid, diet, abu) %>%
  pivot_wider(names_from = diet, values_from = abu) %>%
  dplyr::select(-proteinid)

# plot host - micro ratio

proteins_origin <- proteins %>%
  filter(origin %in% c("pig", "micro")) %>% # only host and microbial proteins
  group_by(sampleid, origin) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  group_by(sampleid) %>%
  mutate(rel_abd = intensity/sum(intensity)) %>%
  ungroup() %>%
  left_join(meta, by = "sampleid")

proteins_origin %>%
  group_by(matrix, origin) %>%
  summarize(rel_abd = mean(rel_abd), .groups = "drop") %>%
  ggplot(aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = rel_abd, fill = origin)) +
  geom_bar(stat = "identity", position = "stack", width = 0.5) +
  geom_boxplot(data = filter(proteins_origin, origin == "pig"), 
               aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = rel_abd), 
               alpha = 0, width = 0.5, lwd = 1,
               inherit.aes = F) + 
  geom_quasirandom(data = filter(proteins_origin, origin == "pig"), 
                   aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = rel_abd),
                   width = 0.2, alpha = 0.5, show.legend = F) +
  scale_fill_manual(values = colors) +
  labs(x = "", y = "relative abundance", title = "Proportion of microbial and host proteins")

save_big("63_micro_host_ratio_bar")

proteins_origin %>%
  filter_ileum() %>%
  filter(origin == "micro") %>%
  arrange(desc(rel_abd)) # animal 8 often high percentage of microbial proteins

# host-micro ratio

proteins_origin_ratio <- proteins_origin %>%
  dplyr::select(-intensity) %>%
  pivot_wider(values_from = "rel_abd", names_from = "origin") %>%
  mutate(ratio = micro/pig)

combined_comparison(select_response(filter(proteins_origin_ratio, matrix == "ileal digesta"), "ratio"), 
                    transformation = "test") # no sig difference in ileum

combined_comparison(select_response(filter(proteins_origin_ratio, matrix == "faeces"), "ratio"), 
                    transformation = "test") # sig lower ratio in diet4

ggplot(filter(proteins_origin_ratio, matrix == "ileal digesta"), aes(x = diet, y = ratio)) +
  geom_boxplot(outliers = F) +
  geom_quasirandom()

ggplot(filter(proteins_origin_ratio, matrix == "faeces"), aes(x = diet, y = ratio)) +
  geom_boxplot(outliers = F) +
  geom_quasirandom()

# origing barplots for ileal digesta and faeces

proteins %>%
  group_by(sampleid, origin) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  group_by(sampleid) %>%
  mutate(rel_abd = intensity/sum(intensity)) %>%
  ungroup() %>%
  left_join(meta, by = "sampleid") %>%
  group_by(matrix, origin) %>%
  summarize(rel_abd = mean(rel_abd), .groups = "drop") %>%
  mutate(origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rape", "soy"))) %>%
  ggplot(aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = rel_abd, fill = origin)) +
  geom_bar(stat = "identity", position = "stack", width = 0.5) +
  scale_fill_manual(values = colors) +
  labs(x = "", y = "relative abundance", title = "Proportion protein origin")

save_big("63_origin_proteins_bar")

# origin barplots for ileal digesta and faeces, individually for each sample

proteins %>%
  filter_ileum() %>%
  group_by(sampleid, origin) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  group_by(sampleid) %>%
  mutate(rel_abd = intensity/sum(intensity)) %>%
  ungroup() %>%
  left_join(meta, by = "sampleid") %>%
  mutate(origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rape", "soy"))) %>%
  ggplot(aes(x = diet, y = rel_abd, fill = origin)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(limits = c(0,1.001), expand = c(0,0)) + # 100.1 to not exclude rows due to out of range
  scale_fill_manual(values =colors) +
  facet_grid(cols = vars(animal))

save_big("63_origin_proteins_bar_ileum_individual")

proteins %>%
  filter_faeces() %>%
  group_by(sampleid, origin) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  group_by(sampleid) %>%
  mutate(rel_abd = intensity/sum(intensity)) %>%
  ungroup() %>%
  left_join(meta, by = "sampleid") %>%
  mutate(origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rape", "soy"))) %>%
  ggplot(aes(x = diet, y = rel_abd, fill = origin)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(limits = c(0,1.001), expand = c(0,0)) + # 100.1 to not exclude rows due to out of range
  scale_fill_manual(values =colors) +
  facet_grid(cols = vars(animal))

save_big("63_origin_proteins_bar_faeces_individual")

# origin by protein count

proteins %>%
  left_join(meta, by = "sampleid") %>%
  dplyr::select(-sampleid) %>%
  distinct() %>%
  mutate(count = 1) %>%
  group_by(matrix, origin) %>%
  summarize(count = sum(count), .groups = "drop") %>%
  mutate(origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rape", "soy"))) %>%
  ggplot(aes(x = factor(matrix, levels = c("ileal digesta", "faeces")), y = count, fill = origin)) +
  geom_bar(stat = "identity", position = "stack", width = 0.5) +
  scale_fill_manual(values = colors) +
  labs(x = "", y = "relative abundance", title = "Proportion protein origin")

save_big("63_origin_proteincount_bar")
