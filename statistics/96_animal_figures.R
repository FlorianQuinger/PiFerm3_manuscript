source("0_general_functions.R")

library(here)

source("0_general_functions.R")
source("50_omics_functions.R")
source("E:/R/source/ggplot2_theme_animal.R")

# load meta

meta <- readRDS("clean/meta1.RDS") %>%
  mutate(matrix = factor(matrix, levels = c("ileal digesta", "faeces"))) %>%
  mutate(diet = case_when(diet == "1" ~ "CTL",
                          diet == "2" ~ "ACD",
                          diet == "3" ~ "FER",
                          diet == "4" ~ "FER+"),
         diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

##############################
# Figure S1 read stats and contig stats

stats_raw <- read_tsv("../PiFerm3_metagenomics/02_report/02_multiqc/multiqc_data/multiqc_general_stats.txt") %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower) %>%
  dplyr::select(sampleid = sample, reads_raw = "fastqc-total_sequences")

stats_trimmed <- read_tsv("../PiFerm3_metagenomics/02_report/02_multiqc_bbduk/multiqc_data/multiqc_general_stats.txt") %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower)%>%
  dplyr::select(sampleid = sample, reads_trimmed = "fastqc-total_sequences")

stats_filtered <- read_tsv("../PiFerm3_metagenomics/02_report/02_multiqc_bbduk/multiqc_data_1/multiqc_general_stats.txt") %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower)%>%
  dplyr::select(sampleid = sample, reads_filtered = "fastqc-total_sequences")

stats_qtrimmed <- read_tsv("../PiFerm3_metagenomics/02_report/02_multiqc_bbduk/multiqc_data_1_2/multiqc_general_stats.txt") %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower)%>%
  dplyr::select(sampleid = sample, reads_qtrimmed = "fastqc-total_sequences")

stats_clean <- read_tsv("../PiFerm3_metagenomics/02_report/02_multiqc_bbduk/multiqc_data_1_2_3/multiqc_general_stats.txt") %>%
  rename_all(.funs = ~ gsub("\\s+","_", .) %>% tolower)%>%
  dplyr::select(sampleid = sample, reads_clean = "fastqc-total_sequences")

stats <- stats_raw %>%
  inner_join(stats_trimmed, by = "sampleid") %>%
  inner_join(stats_filtered, by = "sampleid") %>%
  inner_join(stats_qtrimmed, by = "sampleid") %>%
  inner_join(stats_clean, by = "sampleid") %>%
  mutate(sampleid = str_remove_all(sampleid, "AP3_|_1|_2")) %>%
  inner_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  distinct()

stats_reads <- stats %>%
  dplyr::select(-reads_trimmed, -reads_filtered, -reads_qtrimmed) %>%
  pivot_longer(-c(sampleid, matrix), names_to = "step", values_to = "reads") %>%
  mutate(step = str_remove(step, "reads_"),
         step = factor(step, levels = c("raw", "trimmed", "filtered", "qtrimmed", "clean")))

figS1a <- ggplot(stats_reads, aes(x = step, y = reads, fill = matrix)) +
  geom_boxplot(outliers = F, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_quasirandom(dodge.width = 0.5, show.legend = F) +
  labs(y = "Reads (Mio.)", x = "", fill = "Sample type") +
  scale_color_manual(values = colors)

stats_reads_removed <- stats %>%
  mutate(removed_contaminants = (reads_raw-reads_filtered)/reads_raw*100,
         removed_quality = (reads_filtered-reads_qtrimmed)/reads_filtered*100,
         removed_host = (reads_qtrimmed-reads_clean)/reads_qtrimmed*100) %>%
  dplyr::select(sampleid, matrix, starts_with("removed")) %>%
  pivot_longer(-c(sampleid, matrix), names_to = "step", values_to = "removed") %>%
  mutate(step = str_remove(step, "removed_"),
         step = factor(step, levels=c("contaminants", "quality", "host")))

figS1b <- ggplot(stats_reads_removed, aes(x = step, y = removed, fill = matrix)) +
  geom_boxplot(outliers = F, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_quasirandom(dodge.width = 0.5, show.legend = F) +
  labs(x = "", y = "Removed reads (%)", title = "", fill = "Sample type")

quast <- list.files("../PiFerm3_metagenomics/02_report/03_contigs_quast/")
quast_list <- list()

for (i in 1:length(quast)) {
  sampleid <- quast[i]
  filename <- paste0("../PiFerm3_metagenomics/02_report/03_contigs_quast/", sampleid, "/", "transposed_report.tsv")
  report <- read_tsv(filename) %>%
    mutate(sampleid = sampleid)
  quast_list[[i]] <- report
}

quast_report <- bind_rows(quast_list) %>%
  dplyr::select(sampleid, "Number of contigs (thousand)" = "# contigs", "Total length (Mbp)" = "Total length",
                "N50 (bp)" = "N50", "L50 (No.)" = "L50") %>%
  mutate(sampleid = str_remove_all(sampleid, "AP3_|_1|_2"),
         `Number of contigs (thousand)` = `Number of contigs (thousand)` / 10^3,
         `Total length (Mbp)` = `Total length (Mbp)` / 10^6) %>%
  inner_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  pivot_longer(-c(sampleid, matrix), names_to = "parameter", values_to = "value")

quast_report %>%
  filter(parameter == "contigs") %>%
  pull(value) %>%
  sum()

figS1c <- ggplot(quast_report, aes(x = matrix, y = value, fill = matrix)) +
  geom_boxplot(show.legend = T) +
  geom_quasirandom(width = 0.3, show.legend = F) +
  facet_wrap(~parameter, scales = "free_y") +
  labs(x = "", title = "", y = "", fill = "Sample type")

figS1 <- (figS1a | figS1b) /
  figS1c +
  plot_layout(widths = c(1,1), heights = c(2,3), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold"), legend.position = "bottom")

ggsave(filename= "96_figS1.jpeg",
       plot = figS1,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)

##############################
# Figure S2 bin stats

bin_stats <- read_tsv("../PiFerm3_metagenomics/02_report/05_bin_assembly_stats/stats.txt") %>%
  mutate(bin = str_remove(filename, "/pfs/10/work/ho_yogau97-PiFerm3/PiFerm3_metagenomics/00_data/04_bins_filtered/"),
         bin = str_remove(bin, ".fa"),
         contig_bp = contig_bp/10^6,
         gc_avg = gc_avg * 100) %>% # to Mb
  dplyr::select(bin, "Length (Mbp)" = contig_bp, "Number of Contigs" = n_contigs, "N50 (bp)" = ctg_L50, 
                "L50 (No.)" = ctg_N50, "GC content (%)" = gc_avg) %>%
  pivot_longer(-bin, names_to="parameter", values_to="value") %>%
  mutate(parameter = factor(parameter, levels = c("L50 (No.)", "N50 (bp)", "GC content (%)", "Number of Contigs", "Length (Mbp)")))

figS2a <- ggplot(bin_stats, aes(x = 1, y = value)) +
  geom_violin(show.legend = F, fill = "lightblue", draw_quantiles =  c(0.25, 0.5, 0.75)) +
  geom_quasirandom(alpha = .5, size = 1) +
  facet_wrap(~parameter, scales = "free_y") +
  labs(x = "", y = "") +
  theme(axis.text.x = element_blank()) 

bin_quality <- read_tsv("../PiFerm3_metagenomics/02_report/04_checkm2/quality_report.tsv") %>%
  dplyr::select(bin = Name, Completeness, Contamination) %>%
  filter(Completeness >= 50 & Contamination <= 5) %>% # only bins that pass filter criteria (names do not match with bin_stats)
  ungroup() %>%
  pivot_longer(-bin, names_to = "parameter", values_to="value")
#filter(bin %in% bin_stats$bin) # only bins that passed filtering

figS2b <- ggplot(pivot_wider(bin_quality, names_from = "parameter", values_from = "value"), aes(x = Completeness, y = Contamination)) +
  geom_rect(aes(xmin = 90, xmax = 100.5, ymin = -0.1, ymax = 5), fill = "#b2df8a") +
  geom_rect(aes(xmin = 70, xmax = 90, ymin = -0.1, ymax = 5), fill = "#ffff99") +
  geom_rect(aes(xmin = 50, xmax = 70, ymin = -0.1, ymax = 5), fill = "#fdbf6f") +
  # geom_density_2d_filled(alpha = 0.3, show.legend = F) +
  # geom_density_2d() +
  geom_point(color = "white", fill = "blue", shape = 21, alpha = 0.5, size = 2) +
  labs(x = "Completeness (%)", y = "Contamination (%)") +
  scale_y_continuous(limits = c(-0.1,5), expand = c(0,0)) +
  scale_x_continuous(limits = c(50,100.5), expand = c(0,0))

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

figS2c <- ggplot(unmapped_bins, aes(x = matrix, y = rel_abd, fill = matrix)) +
  geom_boxplot(outliers = F, show.legend = F) +
  geom_quasirandom(width = 0.3, show.legend = F) +
  labs(y = "Relative abundance (%)", x = "", fill = "Sample type")+
  theme(legend.position = c(0.25,.7))

figS2 <- figS2a /
  (figS2b | figS2c) +
  plot_layout(heights = c(3,2)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"))

ggsave(filename= "96_figS2.jpeg",
       plot = figS2,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)

##################################
# Figure 1 metabolomics ileum

nmr_ileum_dm <- readRDS("clean/7_nmr_ileum_dm.RDS") 

il_dm <- prepare_metabolomics(nmr_ileum_dm)

il_dm_table <- loop_comparison_metabolomics(il_dm, y_axis = "mmol/kg DM", table_title = "NMR ileum DM", 
                                            save_name = "ileum_dm", save = save)

il_dm_table_filtered <- il_dm_table %>%
  dplyr::select(diet, alanine, aspartate, glutamate, isobutyrate, `n-acetylglycine`, propionate) %>%
  pivot_longer(-diet, names_to = "metabolite", values_to = "value") %>%
  pivot_wider(values_from = value, names_from = diet) %>%
  pivot_longer(c("CTL", "ACD", "FER", "FER+"), names_to = "diet", values_to = "value") %>%
  dplyr::rename(SE = `Pooled SEM`, p_adj = `P-adj`) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")),
         cld = str_extract(value, "[a-z]+"),
         value = as.numeric(str_remove(value, "[a-z]+")),
         SE = as.numeric(SE),
         upper = value + SE, 
         lower = value - SE,
         metabolite = factor(metabolite, levels = c("glutamate", "alanine", "aspartate", "propionate", "isobutyrate", "n-acetylglycine")))

fig1 <- ggplot(il_dm_table_filtered, aes(x = metabolite, fill = diet)) +
  geom_errorbar(aes(ymax = upper, ymin = lower), width = 0.1, size = 0.5,
                position = position_dodge(width = 0.9)) +
  geom_bar(aes(y = value), stat = "identity", position = position_dodge(width = .9), color = "grey20")+
  geom_text(aes(y = ifelse(value > 4, value -1.5, value+1.75), label = cld), 
            size = 4, position = position_dodge(width = 0.9), hjust = 0.5, family = "arial") +
  annotate("text", x = 1, y = 28, family = "arial", size = 4,
           label = expression(italic(P)~"= 0.007")) +
  annotate("text", x = 2, y = 18, family = "arial", size = 4,
           label = expression(italic(P)~"= 0.048")) +
  annotate("text", x = 3, y = 10, family = "arial", size = 4,
           label = expression(italic(P)~"= 0.042")) +
  annotate("text", x = 4, y = 12, family = "arial", size = 4,
           label = expression(italic(P)~"= 0.041")) +
  annotate("text", x = 5, y = 7, family = "arial", size = 4,
           label = expression(italic(P)~"= 0.019")) +
  annotate("text", x = 6, y = 8, family = "arial", size = 4,
           label = expression(italic(P)~"< 0.001")) +
  scale_fill_manual(values = colors) +
  scale_y_continuous(expand = expansion(mult = c(0, .05))) +
  labs(x = "", y = "Concentration (mmol/kg DM)", fill = "Diet") +
  theme(legend.position = c(.75,.8),
        axis.title.x = element_blank()) +
  guides(fill=guide_legend(nrow=1))


ggsave(filename= "96_fig1.jpeg",
       plot = fig1,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 6,
       scale=1,
       dpi=1000)

ggsave(filename= "96_fig1.eps",
       plot = fig1,
       device= "eps", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 6,
       scale=1,
       dpi=1000)

###################################
# Metagenomics figure 1 and S3

gtdbtk_rel_abd <- readRDS("clean/5_gtdbtk_bins_long_rel_abd.RDS") 

# ileal digesta 

bray <- create_distance_matrix(input_df = gtdbtk_rel_abd, region = "ileum", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "ileum", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "ileum", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

fig2a <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  geom_text(data = x_centers, mapping = aes(x = c1, y = c2, label = treatments_cld),
            color = "white", family = "arial", size = 4) +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  guides(fill = guide_legend(byrow = TRUE)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = c(.2,.8),
        legend.key.height = unit(10,"points"))

# faeces 

bray <- create_distance_matrix(input_df = gtdbtk_rel_abd, region = "faeces", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "faeces", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "faeces", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

figS3a <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = c(.2,.8),
        legend.key.height = unit(10,"points"))

# taxonomy barplots

gtdbtk_tax_rel_abd_filtered <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_rel_abd_filtered.RDS")

filtered_table_il_s <- filter_ktable(ktable = gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", 
                                     selected_matrix = "ileal digesta")
aggregated_table_il_s <- aggregate_low_abundant_taxa(filtered_table = filtered_table_il_s, threshold = 1)

filtered_table_fa_s <- filter_ktable(ktable = gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", 
                                     selected_matrix = "faeces")
aggregated_table_fa_s <- aggregate_low_abundant_taxa(filtered_table = filtered_table_fa_s, threshold = 1)


color_vector <- c(sort(unique(c(aggregated_table_il_s$name, aggregated_table_fa_s$name)))) 

color_df <- color_vector %>%
  as_tibble() %>%
  dplyr::rename(name = value) %>%
  filter(!name == "other") %>%
  add_row(name = "other") %>%
  add_column(color = c(colors[1:length(color_vector)-1], "grey")) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

plotting_table <- aggregated_table_il_s %>%
  inner_join(meta, by = "sampleid") %>%
  group_by(diet, name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop")%>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

fig2b <- ggplot(plotting_table, aes(x = diet, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Species") +
  scale_fill_manual(values = filter(color_df, name %in% plotting_table$name)$color) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  theme(legend.key.size = unit(10, "points"),
        axis.title.x = element_blank())


plotting_table <- aggregated_table_fa_s %>%
  inner_join(meta, by = "sampleid") %>%
  group_by(diet, name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop")%>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

figS3b <- ggplot(plotting_table, aes(x = diet, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Species") +
  scale_fill_manual(values = filter(color_df, name %in% plotting_table$name)$color) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  theme(legend.key.size = unit(10, "points"),
        axis.title.x = element_blank())

# Differential abundance results

gtdbtk_tax_reads_filtered <- readRDS("clean/5_gtdbtk_taxonomy_bins_long_reads_filtered.RDS") 

# ileal digesta species

filtered_table <- filter_ktable(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                selected_matrix = "ileal digesta")

matrix <- prepare_table_for_ancombc(filtered_table)

filtered_meta <- filter_meta(meta = meta, selected_matrix = "ileal digesta") %>%
  column_to_rownames("sampleid")

# perform ancombc
output <- ancombc2(data = matrix, meta_data = filtered_meta, fix_formula = "diet + animal + period", 
                   p_adj_method = "holm", group = "diet", n_cl = 8, verbose = T, global = T, pairwise = T,
                   taxa_are_rows = F, mdfdr_control = list(fwer_ctrl_method = "holm", B = 1000)) 

res_pair_list <- list()
comparisons <- c("dietACD", "dietFER", "dietFER+", "dietFER_dietACD", "dietFER+_dietACD", "dietFER+_dietFER")
comparisons_renamed <- c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")

for (i in 1:length(comparisons)) {
  current_comparison <- comparisons[i]
  current_lfc <- str_c("lfc_", current_comparison)
  current_se <- str_c("se_", current_comparison)
  current_p <- str_c("p_", current_comparison)
  current_q <- str_c("q_", current_comparison)
  current_ss <- str_c("passed_ss_", current_comparison)
  
  res_pair_filtered <- output$res_pair %>%
    dplyr::select(taxon, lfc = !!sym(current_lfc), se = !!sym(current_se), p = !!sym(current_p),
                  q = !!sym(current_q), ss = !!sym(current_ss)) %>%
    mutate(comparison = comparisons_renamed[i]) %>%
    mutate(comparison = factor(comparison, levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  res_pair_list[[i]] <- res_pair_filtered
  names(res_pair_list)[i] <- comparisons_renamed[i]
}

p1 <- create_waterfall_plot_from_list(res_pair_list)
figS3c <- (p1[[1]] + theme(axis.title.x = element_text(size = 10),
                           plot.margin = margin(0,10,0,0)) | 
             p1[[2]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) |
             p1[[3]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) )/
  (p1[[4]] + theme(axis.title.x = element_text(size = 10),
                   plot.margin = margin(0,10,0,0))|
     p1[[5]] + theme(axis.title.x = element_text(size = 10),
                     plot.margin = margin(0,10,0,0)) )

#faeces species

# ileal digesta species

filtered_table <- filter_ktable(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                selected_matrix = "faeces")

matrix <- prepare_table_for_ancombc(filtered_table)

filtered_meta <- filter_meta(meta = meta, selected_matrix = "faeces") %>%
  column_to_rownames("sampleid")

# perform ancombc
output <- ancombc2(data = matrix, meta_data = filtered_meta, fix_formula = "diet + animal + period", 
                   p_adj_method = "holm", group = "diet", n_cl = 8, verbose = T, global = T, pairwise = T,
                   taxa_are_rows = F, mdfdr_control = list(fwer_ctrl_method = "holm", B = 1000)) 

res_pair_list <- list()
comparisons <- c("dietACD", "dietFER", "dietFER+", "dietFER_dietACD", "dietFER+_dietACD", "dietFER+_dietFER")
comparisons_renamed <- c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")

for (i in 1:length(comparisons)) {
  current_comparison <- comparisons[i]
  current_lfc <- str_c("lfc_", current_comparison)
  current_se <- str_c("se_", current_comparison)
  current_p <- str_c("p_", current_comparison)
  current_q <- str_c("q_", current_comparison)
  current_ss <- str_c("passed_ss_", current_comparison)
  
  res_pair_filtered <- output$res_pair %>%
    dplyr::select(taxon, lfc = !!sym(current_lfc), se = !!sym(current_se), p = !!sym(current_p),
                  q = !!sym(current_q), ss = !!sym(current_ss)) %>%
    mutate(comparison = comparisons_renamed[i]) %>%
    mutate(comparison = factor(comparison, levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  res_pair_list[[i]] <- res_pair_filtered
  names(res_pair_list)[i] <- comparisons_renamed[i]
}

p1 <- create_waterfall_plot_from_list(res_pair_list)
figS3d <- (p1[[1]] + theme(axis.title.x = element_text(size = 10),
                           plot.margin = margin(0,10,0,0)) | 
             p1[[2]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) |
             p1[[3]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) )/
  (p1[[4]] + theme(axis.title.x = element_text(size = 10),
                   plot.margin = margin(0,10,0,0))|
     p1[[5]] + theme(axis.title.x = element_text(size = 10),
                     plot.margin = margin(0,10,0,0)) )

# single taxon plots
meta <- readRDS("clean/meta1.RDS")

il_ancom_S <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                       selected_matrix = "ileal digesta")

filtered_df <- filter_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", 
                             selected_matrix = "ileal digesta")

taxa_to_plot <- c("Companilactobacillus kimchii", "Weissella confusa", "Enterococcus_B durans",
                  "Limosilactobacillus reuteri", "Exercitatus porcinus", "Actinobacillus_B aerogenes")

for (i in 1:length(taxa_to_plot)) {
  taxon_to_plot <- taxa_to_plot[i]
  
  p_adj <- filter(il_ancom_S$ancombc_output$res_global, taxon == taxon_to_plot)$q_val
  Print <- round_p_value(p_adj)
  
  taxon_pvals <- bind_rows(il_ancom_S$res_pair_list) %>%
    filter(taxon ==  taxon_to_plot)
  
  p_matrix <- create_p_matrix_from_df(taxon_pvals)
  
  cld <- generate_cld(p_matrix) %>%
    mutate(cld = treatments_cld,
           cld = str_remove(cld, treatments),
           diet = str_remove(treatments, "diet")) 
  
  taxon_df <- filtered_df %>%
    filter(name == taxon_to_plot) %>%
    left_join(dplyr::select(meta, sampleid, diet), by = "sampleid") %>%
    left_join(cld, by = "diet") %>%
    group_by(diet) %>%
    mutate(mean = median(rel_abd),
           max = max(rel_abd)) %>%
    ungroup() %>%
    mutate(max2 = max(rel_abd)) %>%
    mutate(diet = case_when(diet == 1 ~ "CTL",
                            diet == 2 ~ "ACD",
                            diet == 3 ~ "FER",
                            diet == 4 ~ "FER+")) %>%
    mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+"))) %>%
    add_column(p_value = Print)
  
  if (i == 1) {
    taxa_df <- taxon_df
  } else {
    taxa_df <- rbind(taxa_df, taxon_df)
  }
}

taxa_df <- taxa_df %>%
  mutate(name = case_when(name == "Companilactobacillus kimchii" ~ "*Compani-<br>lactobacillus<br>kimchii*",
                          name == "Weissella confusa" ~ "*Weissella<br>confusa*",
                          name == "Enterococcus_B durans" ~ "*Enterococcus_B<br>durans*",
                          name == "Limosilactobacillus reuteri" ~ "*Limosi-<br>lactobacillus<br>reuteri*",
                          name == "Exercitatus porcinus" ~ "*Exercitatus<br>porcinus*",
                          name == "Actinobacillus_B aerogenes" ~ "*Actinobacillus_B<br>aerogenes*"),
         name = factor(name, levels = c("*Compani-<br>lactobacillus<br>kimchii*", "*Weissella<br>confusa*", 
                                        "*Enterococcus_B<br>durans*",
                                        "*Limosi-<br>lactobacillus<br>reuteri*", "*Exercitatus<br>porcinus*", 
                                        "*Actinobacillus_B<br>aerogenes*")))

fig2c <- ggplot(taxa_df, aes(x = diet, y = rel_abd, fill = diet)) +
  geom_boxplot(outliers = F, width = 0.5, alpha = .5, show.legend = T) +
  geom_quasirandom(show.legend = F, width = .2, size = .5) +
  geom_text(aes(y = max + max2*0.1, label = cld), size = 4, family = "arial") +
  facet_wrap(~name, nrow = 1, scales = "free_y") +
  #annotate("text", x = 2.5, y = max(taxon_df$rel_abd), label = paste("q", Print), size = 6) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Diet") +
  scale_fill_manual(values = colors) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.position = c(.95,.65),
        strip.text = element_markdown(size=10, color = "black"))

fa_ancom_S <- perform_ancombc_and_plot(ktable = gtdbtk_tax_reads_filtered, meta = meta, selected_rank = "S", 
                                       selected_matrix = "faeces")

filtered_df <- filter_ktable(gtdbtk_tax_rel_abd_filtered, meta = meta, selected_rank = "S", 
                             selected_matrix = "faeces")

taxa_to_plot <- c("Limosilactobacillus reuteri")

for (i in 1:length(taxa_to_plot)) {
  taxon_to_plot <- taxa_to_plot[i]
  
  p_adj <- filter(il_ancom_S$ancombc_output$res_global, taxon == taxon_to_plot)$q_val
  Print <- round_p_value(p_adj)
  
  taxon_pvals <- bind_rows(il_ancom_S$res_pair_list) %>%
    filter(taxon ==  taxon_to_plot)
  
  p_matrix <- create_p_matrix_from_df(taxon_pvals)
  
  cld <- generate_cld(p_matrix) %>%
    mutate(cld = treatments_cld,
           cld = str_remove(cld, treatments),
           diet = str_remove(treatments, "diet")) 
  
  taxon_df <- filtered_df %>%
    filter(name == taxon_to_plot) %>%
    left_join(dplyr::select(meta, sampleid, diet), by = "sampleid") %>%
    left_join(cld, by = "diet") %>%
    group_by(diet) %>%
    mutate(mean = median(rel_abd),
           max = max(rel_abd)) %>%
    ungroup() %>%
    mutate(max2 = max(rel_abd)) %>%
    mutate(diet = case_when(diet == 1 ~ "CTL",
                            diet == 2 ~ "ACD",
                            diet == 3 ~ "FER",
                            diet == 4 ~ "FER+")) %>%
    mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+"))) %>%
    add_column(p_value = Print)
  
  if (i == 1) {
    taxa_df <- taxon_df
  } else {
    taxa_df <- rbind(taxa_df, taxon_df)
  }
}

taxa_df <- taxa_df %>%
  mutate(name = str_c("*", name, "*"),
         name = str_replace(name, " ", "<br>"))

fig2d <- ggplot(taxa_df, aes(x = diet, y = rel_abd, fill = diet)) +
  geom_boxplot(outliers = F, width = 0.5, alpha = .5, show.legend = T) +
  geom_quasirandom(show.legend = F, width = .2, size = .5) +
  geom_text(aes(y = max + max2*0.1, label = cld), size = 4, family = "arial") +
  facet_wrap(~name, nrow = 1, scales = "free_y") +
  #annotate("text", x = 2.5, y = max(taxon_df$rel_abd), label = paste("q", Print), size = 6) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Diet") +
  scale_fill_manual(values = colors) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.position = "bottom",
        strip.text = element_markdown(size=10, color = "black"))

# kegg functions

kegg_reads_filtered <- readRDS("clean/5_kegg_bins_long_reads_filtered.RDS") 

# filter
filtered_df <- filter_ileum(kegg_reads_filtered)

edger_object <- create_edger_object(filtered_df, abundance_column = "reads")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "ileal digesta",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS4a <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 0)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.35),
        legend.key.height = unit(10,"points"))

# enrichment

enrichment <- enrich_kegg(edger_results, save = F) 

enrichment_filtered <- enrichment %>%
  group_by(Description, direction) %>%
  filter(min(qvalue) < .05,
         max(Count) > 15) %>%
  ungroup() %>%
  filter(qvalue < .05) %>%
  mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                              contrast == "diet3-diet1" ~ "FER vs. CTL",
                              contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                              contrast == "diet3-diet2" ~ "FER vs. ACD",
                              contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                              contrast == "diet4-diet3" ~ "FER+ vs. FER"),
         contrast = factor(contrast, 
                           levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                      "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")),
         direction = ifelse(direction == "overexpressed", "Increased KO", "Decreased KO"),
         direction = factor(direction, levels = c("Increased KO", "Decreased KO"))) 
  
fig2e1 <- ggplot(enrichment_filtered %>% filter(direction == "Increased KO"), 
                 aes(x = contrast, y = Description, size = Count, fill = qvalue)) +
  geom_point(shape = 21, color = "grey20", show.legend = T) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(fill = "q-value", title = "Increased KO") +
  theme(axis.title.x =element_blank(),
        axis.text.x = element_blank(),
        axis.title.y = element_blank(),
        panel.grid = element_line(color = "snow3", linewidth = .1),
        legend.key.width = unit(10, "points")) +
  scale_fill_gradient(low = "red", high = "snow4", limits = c(0,.05)) +
  scale_size_continuous(range = c(1,3), limits = c(min(enrichment_filtered$Count),
                                                   max(enrichment_filtered$Count)))

fig2e2 <- ggplot(enrichment_filtered %>% filter(direction == "Decreased KO"),
                 aes(x = contrast, y = Description, size = Count, fill = qvalue)) +
  geom_point(shape = 21, color = "grey20", show.legend = T) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(fill = "q-value", title = "Decreased KO") +
  theme(axis.title.x =element_blank(),
        axis.title.y = element_blank(),
        panel.grid = element_line(color = "snow3", linewidth = .1),
        legend.key.width = unit(10, "points")) +
  scale_fill_gradient(low = "red", high = "snow4", limits = c(0,.05)) +
  scale_size_continuous(range = c(1,3), limits = c(min(enrichment_filtered$Count),
                                                   max(enrichment_filtered$Count)))


# filter
filtered_df <- filter_faeces(kegg_reads_filtered)

edger_object <- create_edger_object(filtered_df, abundance_column = "reads")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "faeces",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS4b <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 5)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.35),
        legend.key.height = unit(10,"points"))

fig2 <- ((free(fig2a) | fig2b) +  plot_layout(widths = c(3,1))) /
  free(fig2c) /
  (free(fig2d) | (free((fig2e1 / fig2e2)+plot_layout(guides = "collect", heights = c(2,4))))) +
  plot_layout(heights = c(3,3,4)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", "e"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_fig2.jpeg",
       plot = fig2,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

ggsave(filename= "96_fig2.eps",
       plot = fig2,
       device= "eps", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

figS3 <- ((free(figS3a) | figS3b) + plot_layout(widths = c(3,1))) /
  free(figS3c) /
  free(figS3d) +
  plot_layout(heights = c(3,4,2)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "", "", "", "", "d", "", "", "", "", ""))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"))

ggsave(filename= "96_figS3.jpeg",
       plot = figS3,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

figS4 <- figS4a /
  figS4b +
  plot_annotation(tag_levels = list(c("a", "b"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"), 
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS4.jpeg",
       plot = figS4,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

#############################
# Metaproteomics Figure 3, (4), S5, S6, S7, S8, S10

# load meta

meta <- readRDS("clean/meta1.RDS") %>%
  mutate(matrix = factor(matrix, levels = c("ileal digesta", "faeces"))) %>%
  mutate(diet = case_when(diet == "1" ~ "CTL",
                          diet == "2" ~ "ACD",
                          diet == "3" ~ "FER",
                          diet == "4" ~ "FER+"),
         diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

# Proteins shared between ileum and faeces

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") 

proteins_upset <- proteins_norm_imp %>%
  left_join(dplyr::select(meta, sampleid, matrix), by = "sampleid") %>%
  group_by(matrix, proteinid, origin) %>%
  summarize(intensity = sum(intensity), .groups = "drop") %>%
  mutate(abu = ifelse(intensity > 0, 1, 0)) %>%
  dplyr::select(-intensity) %>%
  pivot_wider(names_from = "matrix", values_from = "abu") %>%
  mutate(faeces = ifelse(is.na(faeces), 0, faeces),
         `ileal digesta` = ifelse(is.na(`ileal digesta`), 0, `ileal digesta`)) %>%
  mutate(combination = case_when(faeces == 1 & `ileal digesta` == 1 ~ "faeces+ileal digesta",
                                 faeces == 1 & `ileal digesta` == 0  ~ "faeces",
                                 faeces == 0 & `ileal digesta` == 1  ~ "ileal digesta")) 

proteins_upset_combinations <- proteins_upset %>%
  group_by(combination) %>%
  summarise(count = length(combination), .groups = "drop") %>%
  arrange(desc(count)) %>%
  mutate(combination = factor(combination, levels = combination))

proteins_upset_combinations_points <- proteins_upset_combinations %>%
  mutate(subjects = combination) %>%
  separate_rows(subjects, sep = "\\+") %>%
  mutate(subjects = factor(subjects, levels = c("ileal digesta", "faeces")))

proteins_upset <- proteins_upset %>%
  mutate(combination = factor(combination, levels = proteins_upset_combinations$combination)) %>%
  group_by(combination) %>%
  mutate(total_count = length(combination)) %>%
  ungroup() %>%
  mutate(origin = ifelse(origin == "rape", "rapeseed", origin),
         origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rapeseed"))) %>%
  mutate(label = scales::comma(total_count))


proteins_upset_matrix <- proteins_upset %>% 
  dplyr::select(proteinid, faeces, `ileal digesta`) %>%
  pivot_longer(-proteinid, names_to = "matrix", values_to = "abu") %>%
  group_by(matrix) %>%
  summarise(count = sum(abu), .groups = "drop") %>%
  mutate(matrix = factor(matrix, levels = c("ileal digesta", "faeces"))) %>%
  mutate(label = scales::comma(count))

bar <- ggplot(proteins_upset, aes(x = combination, fill = origin)) +
  geom_bar(stat = "count", show.legend = F) +
  geom_text(aes(y = total_count+500, label = label), family = "arial") +
  scale_fill_manual(values = colors[-c(1:4)]) +
  scale_y_continuous(limits = c(0, 11000), expand = c(0,0)) +
  labs(y = "protein groups") +
  theme(axis.text.x = element_blank(),
        #axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        panel.border = element_blank(),
        axis.line.x = element_blank())

legend <- ggplot(proteins_upset, aes(x = combination, fill = origin)) +
  geom_bar() +
  scale_fill_manual(values = colors[-c(1:4)]) +
  labs(fill = "Origin") + 
  theme(legend.key.size = unit(10, "points"))
legend <- get_legend(legend)
ggdraw(legend)

points <- ggplot(proteins_upset_combinations_points, aes(x = combination, y = subjects)) +
  geom_point(size = 4, color = "grey20") +
  geom_line(aes(group = combination), lwd = 1.5, color = "grey20") +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_blank(),
        axis.line.y = element_blank(),
        panel.border = element_blank(),
        panel.grid = element_line(color = "snow4", linewidth = .1))

bar2 <- ggplot(proteins_upset_matrix, aes(x = -count, y = matrix)) +
  geom_bar(stat = "identity", width = 0.5) +
  geom_text(aes(x = -5000, label = label), color = "white", family = "arial") +
  scale_x_continuous(limits = c(0, -17000), expand = c(0,0)) +
  theme_void() +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        panel.border = element_blank())

layout <- c("
DDAAAA
DDAAAA
DDAAAA
BBCCCC")

figS5a <- free(bar, type = "label") + bar2 + points + legend +
  plot_layout(design = layout)

# Abundance of protein origin

proteins_norm_imp_rel_abd <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS")

proteins_origin <- proteins_norm_imp_rel_abd %>%
  left_join(meta, by = "sampleid") %>%
  group_by(matrix, sampleid, origin) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop") %>%
  group_by(matrix, origin) %>%
  mutate(mean = mean(rel_abd)) %>%
  ungroup() %>%
  mutate(origin = ifelse(origin == "rape", "rapeseed", origin),
         origin = factor(origin, levels = c("micro", "pig", "pea", "wheat", "barley", "rapeseed")))

figS5b <- ggplot(proteins_origin, aes(x = matrix, y = rel_abd, fill = origin)) +
  #geom_bar(aes(y = mean), stat = "identity", position = position_dodge(width = .8)) +
  geom_quasirandom(aes(group = origin), dodge.width = 0.8, size = 1.5, alpha = 0.5, shape = 21, color = "grey20", 
                   show.legend = F) +
  geom_boxplot(position = position_dodge(width = 0.8), outliers = F, alpha = .5, show.legend = T) +
  labs(y = "Relative abundance (%)",
       fill = "Origin") +
  scale_fill_manual(values = colors[-c(1:4)]) +
  scale_y_continuous(limits = c(0, 90), expand = c(0,0)) +
  theme(axis.title.x = element_blank(), 
        legend.position = c(.8,.5), 
        legend.key.size = unit(10, "points"))


# nFR

nfr <- readRDS("temp/68_nfr.RDS") %>%
  dplyr::select(-diet) %>%
  left_join(dplyr::select(meta, sampleid, diet))

#comparison

nfr_il <- select_matrix(nfr, "ileal digesta")
nfr_fa <- select_matrix(nfr, "faeces")

comp_nfr_il <- combined_comparison(select_response(nfr_il, "nFR"), transformation = "test")
comp_nfr_fa <- combined_comparison(select_response(nfr_fa, "nFR"), transformation = "test")

table_nfr_il <- create_results_table(select_response(nfr_il, "nFR"), comp_nfr_il, response = "nFR_il", digits = 2)
table_nfr_fa <- create_results_table(select_response(nfr_fa, "nFR"), comp_nfr_fa, response = "nFR_fa", digits = 2)

table_nfr <- table_nfr_il %>%
  inner_join(table_nfr_fa, by = "diet") %>%
  pivot_longer(-diet, names_to = "index", values_to = "value") %>%
  pivot_wider(names_from = "diet", values_from = "value") %>%
  pivot_longer(c("CTL", "ACD", "FER", "FER+"), names_to = "diet", values_to = "mean") %>%
  separate(index, into = c("index", "region"), sep = "_") %>%
  mutate(matrix = ifelse(region == "il", "ileal digesta", "faeces")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

nfr_combined <- nfr %>%
  left_join(table_nfr, by = c("matrix", "diet")) %>%
  group_by(matrix, index) %>%
  mutate(max_value = max(nFR)) %>% # for p value y value
  ungroup() %>%
  mutate(matrix = ifelse(matrix == "ileal digesta", "Ileal digesta", "Faeces"),
         matrix = factor(matrix, levels = c("Ileal digesta", "Faeces"))) 

fig3a <- ggplot(nfr_combined, aes(x = diet, y = nFR, fill = diet)) +
  geom_boxplot(outliers = F, position = position_dodge(width = .9), show.legend = F, alpha = .5) +
  geom_quasirandom(aes(), dodge.width = .9, show.legend = F, width = .2) +
  geom_text(aes(x = 2.5, y = max_value*1.05, label = paste0("italic(P) == ", `P-value`)), 
            parse = TRUE, size = 4, family = "arial") +
  facet_wrap(~matrix, scales = "free_y") +
  scale_fill_manual(values = colors) +
  theme(axis.title.x = element_blank())

# Beta diversity 

taxa_norm_imp <- readRDS("clean/6_gut_taxa_long_norm_imp_rel_abd_filtered.RDS")

# ileal digesta 

bray <- create_distance_matrix(input_df = taxa_norm_imp, region = "ileum", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "ileum", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "ileum", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

fig3b <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  guides(fill = guide_legend(byrow = TRUE)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = c(.8,.8),
        legend.key.height = unit(10,"points"))


# faeces 

bray <- create_distance_matrix(input_df = taxa_norm_imp, region = "faeces", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "faeces", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "faeces", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

figS5c <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = c(.175,.775),
        legend.key.height = unit(10,"points"))

# Taxonomy barplots

taxonomy_norm_imp_rel_abd <- readRDS("clean/6_gut_taxonomy_long_norm_imp_rel_abd_filtered.RDS")

filtered_table_il_g <- filter_ktable(ktable = taxonomy_norm_imp_rel_abd, meta = meta, selected_rank = "G", 
                                     selected_matrix = "ileal digesta")
aggregated_table_il_g <- aggregate_low_abundant_taxa(filtered_table = filtered_table_il_g, threshold = 1)

filtered_table_fa_g <- filter_ktable(ktable = taxonomy_norm_imp_rel_abd, meta = meta, selected_rank = "G", 
                                     selected_matrix = "faeces")
aggregated_table_fa_g <- aggregate_low_abundant_taxa(filtered_table = filtered_table_fa_g, threshold = 1)


color_vector <- c(sort(unique(c(aggregated_table_il_g$name, aggregated_table_fa_g$name)))) 

color_df <- color_vector %>%
  as_tibble() %>%
  dplyr::rename(name = value) %>%
  filter(!name == "other") %>%
  add_row(name = "other") %>%
  add_column(color = c(colors[1:length(color_vector)-1], "grey")) %>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

plotting_table <- aggregated_table_il_g %>%
  inner_join(meta, by = "sampleid") %>%
  group_by(diet, name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop")%>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

figS5d <- ggplot(plotting_table, aes(x = diet, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Genera") +
  scale_fill_manual(values = filter(color_df, name %in% plotting_table$name)$color) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  theme(legend.key.size = unit(10, "points"),
        axis.title.x = element_blank())


plotting_table <- aggregated_table_fa_g %>%
  inner_join(meta, by = "sampleid") %>%
  group_by(diet, name) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop")%>%
  mutate(name = factor(name, levels = c(unique(name)[-which(unique(name)=="other")], "other")))

figS5e <- ggplot(plotting_table, aes(x = diet, y = rel_abd, fill = name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "Diet", y = "Relative abundance (%)", fill = "Genera") +
  scale_fill_manual(values = filter(color_df, name %in% plotting_table$name)$color) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  theme(legend.key.size = unit(10, "points"),
        axis.title.x = element_blank())

# Differential abundance

taxonomy_norm_imp_intensity <- readRDS("clean/6_gut_taxonomy_long_norm_imp_intensity_filtered.RDS")

# ileal digesta genus

filtered_table <- filter_ktable(ktable = taxonomy_norm_imp_intensity, meta = meta, selected_rank = "G", 
                                selected_matrix = "ileal digesta")

matrix <- prepare_table_for_ancombc(filtered_table)

filtered_meta <- filter_meta(meta = meta, selected_matrix = "ileal digesta") %>%
  column_to_rownames("sampleid")

# perform ancombc
output <- ancombc2(data = matrix, meta_data = filtered_meta, fix_formula = "diet + animal + period", 
                   p_adj_method = "holm", group = "diet", n_cl = 8, verbose = T, global = T, pairwise = T,
                   taxa_are_rows = F, mdfdr_control = list(fwer_ctrl_method = "holm", B = 1000)) 

res_pair_list <- list()
comparisons <- c("dietACD", "dietFER", "dietFER+", "dietFER_dietACD", "dietFER+_dietACD", "dietFER+_dietFER")
comparisons_renamed <- c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")

for (i in 1:length(comparisons)) {
  current_comparison <- comparisons[i]
  current_lfc <- str_c("lfc_", current_comparison)
  current_se <- str_c("se_", current_comparison)
  current_p <- str_c("p_", current_comparison)
  current_q <- str_c("q_", current_comparison)
  current_ss <- str_c("passed_ss_", current_comparison)
  
  res_pair_filtered <- output$res_pair %>%
    dplyr::select(taxon, lfc = !!sym(current_lfc), se = !!sym(current_se), p = !!sym(current_p),
                  q = !!sym(current_q), ss = !!sym(current_ss)) %>%
    mutate(comparison = comparisons_renamed[i]) %>%
    mutate(comparison = factor(comparison, levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  res_pair_list[[i]] <- res_pair_filtered
  names(res_pair_list)[i] <- comparisons_renamed[i]
}

p1 <- create_waterfall_plot_from_list(res_pair_list)
figS6a <- (p1[[1]] + theme(axis.title.x = element_text(size = 10),
                           plot.margin = margin(0,10,0,0)) | 
             p1[[2]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) |
             p1[[3]] + theme(axis.title.x = element_text(size = 10),
                             plot.margin = margin(0,10,0,0)) )/
  (p1[[4]] + theme(axis.title.x = element_text(size = 10),
                   plot.margin = margin(0,10,0,0))|
     p1[[5]] + theme(axis.title.x = element_text(size = 10),
                     plot.margin = margin(0,10,0,0)) )

# correlate ferment associated taxa

ferment_associated <- intersect(
  res_pair_list$`FER vs. CTL` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon),
  res_pair_list$`FER+ vs. CTL` %>% filter(q < 0.05 & lfc > 0) %>% pull(taxon)
)

ferment_associated2 <- ferment_associated[-which(ferment_associated %in% c("CAG-349", "Enterococcus_B", "Aphodomonas"))]

taxa_il_ferment_ass <- taxonomy_norm_imp_rel_abd %>%
  filter_ktable(meta = meta, selected_rank = "G", selected_matrix = "ileal digesta") %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  filter(diet %in% c("FER", "FER+")) %>% # only fermented diets
  dplyr::select(-diet) %>%
  filter(name %in% ferment_associated2) %>%
  pivot_wider(names_from = "name", values_from = "rel_abd") %>%
  column_to_rownames("sampleid") %>%
  as.matrix()


corr_matrix <- corr.test(taxa_il_ferment_ass, method = "pearson", adjust = "fdr")

corr_matrix$p[upper.tri(corr_matrix$p)] <- 1
diag(corr_matrix$p) <- 1

corr_matrix$r[upper.tri(corr_matrix$r)] <- 0
diag(corr_matrix$r) <- 0

p_table <- corr_matrix$p %>%
  as_tibble(rownames = "col1") %>%
  pivot_longer(-col1, names_to = "col2", values_to = "p") %>%
  mutate(p = case_when(p < 0.001 ~ "***",
                       p < 0.01 ~ "**",
                       p < 0.05 ~ "*",
                       .default = ""))

correlation_table2 <- corr_matrix$r %>%
  as_tibble(rownames = "col2") %>%
  pivot_longer(-col2, names_to = "col1", values_to = "r_2") %>%
  mutate(r_round = ifelse(r_2 > 0, format(round(r_2, 2),2), ""))

correlation_table <- corr_matrix$r %>%
  as_tibble(rownames = "col1") %>%
  pivot_longer(-col1, names_to = "col2", values_to = "r") %>%
  left_join(p_table, by = c("col1", "col2")) %>%
  left_join(correlation_table2, by = c("col1", "col2"))
  
fig3c <- ggplot(correlation_table, aes(x = col1, y = col2)) +
  geom_tile(aes(fill = r), color = "snow4") +
  geom_text(aes(label = p), family = "arial") +
  geom_text(aes(label = r_round, color = r_2), family = "arial", show.legend = F, size = 2.5) +
  labs(fill = "r") +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  scale_fill_gradient(low = "white", high = "red", limits = c(0,1)) +
  scale_color_gradient(low = "white", high = "black") +
  coord_fixed() +
  theme(axis.title.x =element_blank(),
        axis.title.y = element_blank(),
        axis.line.x = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 12),
        legend.key.width = unit(10, "points")) 

# FEAST

feast_txt <- read.delim("temp/69_feast_il_prot_source_contributions_matrix.txt", header = T, row.names = 1)

meta_prot_source <- feast_txt %>%
  as_tibble(rownames = "sampleid") %>% 
  pivot_longer(-c(sampleid, Unknown), names_to = "x", values_to = "ferment") %>%
  filter(!is.na(ferment)) %>%
  mutate(sampleid = str_extract(sampleid, "[0-9]{3}")) %>%
  dplyr::select(-x) %>%
  left_join(dplyr::select(meta, sampleid, diet, animal, period, sampling_time), by = "sampleid") %>%
  mutate(rank = row_number(dplyr::desc(ferment))) %>%
  dplyr::rename(unknown = Unknown) %>%
  pivot_longer(c("ferment", "unknown"), names_to = "Source", values_to = "value") %>%
  mutate(value = value*100,
         Source = factor(Source, levels = c("unknown", "ferment")))

fig3d <- ggplot(meta_prot_source, aes(x = rank, y = value)) +
  geom_bar(aes(fill = Source), stat = "identity", position = "stack") +
  geom_point(aes(y = 95, shape = diet, color = diet), size = 3) +
  scale_fill_manual(values = c("grey90","#6a3d9a")) + 
  scale_color_manual(values = c(colors[c(3,4)])) +
  scale_shape_manual(values = c(17,18)) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  labs(y = "Source proportion (%)", shape = "Diet", color = "Diet") +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = c(.65,.6),
        legend.box = "horizontal",
        plot.margin = margin(0,0,5,0))


#faeces genus

filtered_table <- filter_ktable(ktable = taxonomy_norm_imp_intensity, meta = meta, selected_rank = "G", 
                                selected_matrix = "faeces")

matrix <- prepare_table_for_ancombc(filtered_table)

filtered_meta <- filter_meta(meta = meta, selected_matrix = "faeces") %>%
  column_to_rownames("sampleid")

# perform ancombc
output <- ancombc2(data = matrix, meta_data = filtered_meta, fix_formula = "diet + animal + period", 
                   p_adj_method = "holm", group = "diet", n_cl = 8, verbose = T, global = T, pairwise = T,
                   taxa_are_rows = F, mdfdr_control = list(fwer_ctrl_method = "holm", B = 1000)) 

res_pair_list <- list()
comparisons <- c("dietACD", "dietFER", "dietFER+", "dietFER_dietACD", "dietFER+_dietACD", "dietFER+_dietFER")
comparisons_renamed <- c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")

for (i in 1:length(comparisons)) {
  current_comparison <- comparisons[i]
  current_lfc <- str_c("lfc_", current_comparison)
  current_se <- str_c("se_", current_comparison)
  current_p <- str_c("p_", current_comparison)
  current_q <- str_c("q_", current_comparison)
  current_ss <- str_c("passed_ss_", current_comparison)
  
  res_pair_filtered <- output$res_pair %>%
    dplyr::select(taxon, lfc = !!sym(current_lfc), se = !!sym(current_se), p = !!sym(current_p),
                  q = !!sym(current_q), ss = !!sym(current_ss)) %>%
    mutate(comparison = comparisons_renamed[i]) %>%
    mutate(comparison = factor(comparison, levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  res_pair_list[[i]] <- res_pair_filtered
  names(res_pair_list)[i] <- comparisons_renamed[i]
}

p1 <- create_waterfall_plot_from_list(res_pair_list)
figS6b <- p1[[2]] + theme(axis.title.x = element_text(size = 10),
                          plot.margin = margin(0,10,0,0))


# beta diversity based on microbial protein groups

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS")

# filter for bacterial proteins

proteins_norm_imp_micro <- proteins_norm_imp %>%
  filter(origin == "micro") %>%
  recalculate_rel_abd()


# ileal digesta 

bray <- create_distance_matrix(input_df = proteins_norm_imp_micro, region = "ileum", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "ileum", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "ileum", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

figS7a <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  guides(fill = guide_legend(byrow = TRUE)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = c(.175,.775),
        legend.key.height = unit(10,"points"))


# faeces 

bray <- create_distance_matrix(input_df = proteins_norm_imp_micro, region = "faeces", dissimilarity_index = "bray",
                               abundance_column = "rel_abd")

permutation_matrix <- create_permutation_matrix(bray = bray, meta = meta, region = "faeces", 
                                                treatment_col = "diet", design = "double_latin_square")

permanova <- do_permanova(bray, meta = meta, permutation_matrix = permutation_matrix)

cld <- pairwise_permanova(bray, meta = meta, region = "faeces", design = "double_latin_square")
# replace diet groups with cld's for plotting
meta_cld <- meta %>%
  inner_join(cld, by = c("diet"="treatments")) %>%
  mutate(diet = factor(diet, levels = c("CTL", "ACD", "FER", "FER+")))

pcoa <- cmdscale(bray, k = 2, eig = TRUE)

pco1 <- paste0("PCo1 (", round(pcoa$eig[1]/sum(pcoa$eig)*100,1), "%)")
pco2 <- paste0("PCo2 (", round(pcoa$eig[2]/sum(pcoa$eig)*100,1), "%)")

x <- as_tibble(pcoa$points, rownames = "sampleid") %>%
  inner_join(meta_cld, by = "sampleid") %>%
  mutate(treatments_cld = str_extract(treatments_cld, "[a-z]+"))

# calculate centroids
x_centers <- x %>%
  group_by(matrix, diet, treatments_cld) %>%
  summarise(c1 = mean(V1), c2 = mean(V2), .groups = "drop")

Print <- ifelse(permanova$`Pr(>F)`[1] < 0.001, paste("< 0.001"), 
                paste("=", format(round(permanova$`Pr(>F)`[1],3), nsmall = 3)))
R2 <- format(round(permanova$R2[1], 3),nsmall = 3)

figS7b <- ggplot(x) +
  stat_ellipse(aes(x = V1, y = V2, fill = diet),
               level = 0.95, lwd = 1.5, alpha = 0.3, show.legend = F, geom = "polygon") +
  geom_point(aes(x = V1, y = V2, shape = diet, fill = diet), size = 3, color = "grey20") +
  geom_point(data = x_centers, mapping = aes(x = c1, y = c2, shape = diet),
             show.legend = FALSE, size = 6, alpha = .5, fill = "black", color = "black") +
  labs(x = pco1, y = pco2, fill = "Diet", shape = "Diet",
       subtitle = bquote("PERMANOVA:"~R^2 == .(R2)*"," ~ italic(P)~.(Print))) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(22,21,24,23)) +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none",
        legend.key.height = unit(10,"points"))


# differentially abundant protein groups

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") 

proteins_micro <- proteins_norm_imp %>%
  filter(origin == "micro")

# filter
filtered_df <- filter_ileum(proteins_micro)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "ileal digesta",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS7c <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 0)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.075,.85),
        legend.key.height = unit(10,"points"))

# create taxa count plot

taxonomy <- readRDS("clean/6_gut_taxa_long_raw_intensity.RDS") %>%
  dplyr::select(-sampleid, -intensity) %>%
  distinct()

functions <- readRDS("clean/6_gut_functions_long_raw.RDS") %>%
  mutate(cog_cat_name = str_c(cog_category, cog_name, sep = " - "))

edger_results_annotated <- add_functions(edger_results, functions, join_by = "proteinid") %>%
  add_taxonomy(taxonomy, join_by = "bin")

cog_cat_color <- cog_cat_table %>%
  arrange(cog_category) %>%
  add_column(col = colors[1:nrow(cog_cat_table)]) %>%
  add_row(cog_category = "NA",
          description = "NA",
          cat_description = "NA",
          col = "grey") %>%
  mutate(cog_category = factor(cog_category, levels = cog_category)) %>%
  dplyr::select(cog_category, col)

plot_list <- list()

for (i in 1:length(edger_results)) {
  current_df <- edger_results_annotated[[i]]$table_sig %>%
    filter(sig == "sig") %>%
    mutate(direction = ifelse(logFC > 0, 1, -1)) %>%
    mutate(indicator_color = ifelse(logFC > 0, "#33a02c", "#e31a1c")) %>%
    group_by(contrast, direction, indicator_color, G, cog_category) %>%
    summarise(count = length(G), .groups = "drop") %>%
    mutate(count = direction * count) %>%
    group_by(contrast, direction, G) %>%
    mutate(count_sum = sum(count)) %>%
    ungroup()
  helper <- current_df %>%
    dplyr::select(contrast, direction, G, count_sum) %>%
    distinct() %>%
    mutate(rank_desc = row_number(dplyr::desc(count_sum)),
           rank_asc = row_number(count_sum))
  current_df <- current_df %>%
    left_join(helper, by = c("contrast", "direction", "G", "count_sum")) %>%
    filter(direction == -1 & rank_asc <= 5 |
             direction == 1 & rank_desc <= 5) %>%
    arrange(count_sum) %>%
    mutate(cog_category = ifelse(is.na(cog_category), "NA",
                                 str_extract(cog_category, "[A-Z]{1}"))) %>% #only first letter of category
    left_join(cog_cat_color, by = "cog_category") %>%
    mutate(cog_category = factor(cog_category, levels = cog_cat_color$cog_category)) %>%
    mutate(rank_asc = factor(rank_asc, levels = unique(rank_asc))) %>%
    mutate(text_pos = ifelse(direction == 1, G, ""),
           text_neg = ifelse(direction == -1, G, "")) %>%
    mutate(count_pos = ifelse(direction == 1, count_sum, ""),
           count_neg = ifelse(direction == -1, abs(count_sum), ""))
  
  if (i == 1) {
    taxa_counts <- current_df
  } else {
    taxa_counts <- rbind(taxa_counts, current_df)
  }
  
  p <- ggplot(current_df, aes(x = count, y = rank_asc, fill = col))  +
    geom_bar(stat = "identity", position = "stack", show.legend = F, width = 0.7) +
    labs(x = "No. of proteins", y = "Genus", title = current_df$contrast[1]) +
    geom_text(aes(label = text_pos, y = rank_asc, x = 0-0.05*max(abs(count_sum))), 
              hjust = 1, size = 3, family = "arial") +
    geom_text(aes(label = text_neg, y = rank_asc, x = 0+0.05*max(abs(count_sum))),
              hjust = 0, size = 3, family = "arial") +
    geom_text(aes(label = count_pos, y = rank_asc, x = count_sum+0.05*max(abs(count_sum))),
              hjust = 0, size = 3, 
              fontface = "bold", family = "arial") +
    geom_text(aes(label = count_neg, y = rank_asc, x = count_sum-0.05*max(abs(count_sum))), 
              hjust = 1, size = 3,
              fontface = "bold", family = "arial") +
    theme(axis.text.y = element_blank(),
         axis.ticks.y = element_blank(),
         axis.text.x = element_blank(),
         axis.ticks.x = element_blank(),
         axis.title.x = element_text(size = 10),
         axis.title.y = element_text(size = 10),
         plot.title = element_text(size = 10)) +
    scale_x_continuous(limits = c(-1.2*max(abs(current_df$count_sum)), 1.2*max(abs(current_df$count_sum)))) +
    scale_fill_identity() # use colors in column

  plot_list[[i]] <- p
}

cog_cat_color_filtered <- filter(cog_cat_color, cog_category %in% taxa_counts$cog_category)

legend <- ggplot(cog_cat_color_filtered,
                 aes(y = cog_category, fill = cog_category)) +
  geom_bar() + 
  labs(fill = "COG category") +
  scale_fill_manual(values = cog_cat_color_filtered$col) +
  guides(fill = guide_legend(nrow = 2)) +
  theme(legend.key.size = unit(10, "points"))
legend <- get_legend(legend)
ggdraw(legend)

fig3e <- ((plot_list[[1]] | plot_list[[2]] | plot_list[[3]]) /
    (plot_list[[4]] | plot_list[[5]] | plot_list[[6]]) /
  legend) +
  plot_layout(heights = c(3,3,1))

# filter
filtered_df <- filter_faeces(proteins_micro)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "faeces",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS7d <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 0)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.075,.85),
        legend.key.height = unit(10,"points"))


# Proteins of Ckimchii and Weissella

proteins_norm_imp_rel_abd_fe <- readRDS("clean/6_ferment_proteins_long_norm_imp_rel_abd_filtered.RDS") %>%
  filter(sampleid != "409") %>%
  mutate(sample_type = "ferment")

proteins_norm_imp_rel_abd_il <- readRDS("clean/6_gut_proteins_long_norm_imp_rel_abd_filtered.RDS") %>%
  filter_ileum() %>%
  left_join(dplyr::select(meta, sampleid, diet)) %>%
  mutate(sample_type = ifelse(diet %in% c("FER", "FER+"), "ileal digesta fermented", "ileal digesta unfermented")) %>%
  filter(diet %in% c("FER", "FER+")) %>% # only fermented diets
  dplyr::select(-diet)

functions_fe <- readRDS("clean/6_ferment_functions_long_raw.RDS") %>%
  dplyr::select(-ec_id2)

functions <- readRDS("clean/6_gut_functions_long_raw.RDS")

functions_combined <- rbind(functions, functions_fe) %>%
  distinct()

proteins_norm_imp_rel_abd <- rbind(proteins_norm_imp_rel_abd_fe, proteins_norm_imp_rel_abd_il)

proteins_micro_rel_abd_unaggregated <- proteins_norm_imp_rel_abd %>%
  filter(origin == "micro") %>%
  recalculate_rel_abd()

proteins_micro_rel_abd <- proteins_micro_rel_abd_unaggregated %>%
  group_by(sample_type, proteinid) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop") %>%
  left_join(functions_combined, by = "proteinid")

Ckimchi_proteins <- proteins_micro_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF11641")) %>%
  mutate(sampleid = sample_type) %>%
  recalculate_rel_abd()

Ckimchi_venn <- Ckimchi_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1))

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
  labs(y = "Relative abundance (%)", fill = "Protein name") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10),
        legend.key.size = unit(10, "points"))

venn <- ggplot() +
  geom_circle(aes(x0 = 1.5, y0 = 0, r = 1.5), fill = "#33a02c", alpha = .5) +
  geom_circle(aes(x0 = 2.5, y0 = 0, r = 1.5), fill = "#e31a1c", alpha = .5) +
  annotate(geom = "text", x = 0.5, y = 0, label = Ckimchi_venn2$count[2], family = "arial") +
  annotate(geom = "text", x = 2, y = 0, label = Ckimchi_venn2$count[1], family = "arial") +
  annotate(geom = "text", x = 3.5, y = 0, label = Ckimchi_venn2$count[3], family = "arial") +
  annotate(geom = "text", x = 1, y = -2.25, label = "ferment", family = "arial") +
  annotate(geom = "text", x = 3, y = -2.25, label = "ileal digesta", family = "arial") +
  scale_x_continuous(limits = c(-0.1,4.1), expand = c(0,0)) +
  scale_y_continuous(limits = c(-3, 1.6), expand = c(0,0)) +
  theme_void()

figS8a <- (bar / venn) +
  plot_layout(heights = c(10,2), guides = "collect")


Ckimchi_proteins_cor <- Ckimchi_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd, protein_name, preferred_name) %>%
  group_by(proteinid) %>%
  filter(length(proteinid) == 2) %>%
  ungroup() %>%
  pivot_wider(names_from = sample_type, values_from = rel_abd) %>%
  rowwise() %>%
  mutate(cv = sd(c(ferment, `ileal digesta fermented`)) / mean(c(ferment, `ileal digesta fermented`))) %>%
  mutate(label = ifelse(cv > 1.2, preferred_name, "")) %>%
  mutate(label = case_when(proteinid == "MGYGPF11641_00056" ~ "p8-like",
                           proteinid == "MGYGPF11641_00067" ~ "SlpA",
                           .default = label))

cor.test(Ckimchi_proteins_cor$`ileal digesta fermented`, Ckimchi_proteins_cor$ferment)

figS8b <- ggplot(Ckimchi_proteins_cor, aes(x = `ileal digesta fermented`, y = ferment)) +
  geom_point(size = 2) +
  annotate("text", x = 5, y = 50, family = "arial", size = 4,
           label = expression(italic(P)~"< 0.001,"~"r = 0.33")) +
  geom_label_repel(aes(label = label), color = "black", show.legend = F, 
                  max.overlaps = Inf, box.padding = 0.5, min.segment.length = 0.1, max.time = 3, size = 2.5, 
                  segment.color = "grey30") +
  labs(x = "Rel. abundance ileal digesta (%)", y = "Rel. abundance ferment (%)") +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = colors)

# Weissella

Wconfusa_proteins <- proteins_micro_rel_abd %>%
  filter(str_detect(proteinid, "MGYGPF1022")) %>%
  mutate(sampleid = sample_type) %>%
  recalculate_rel_abd()

Wconfusa_venn <- Wconfusa_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1))

Wconfusa_venn2 <- Wconfusa_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd) %>%
  pivot_wider(names_from = "sample_type", values_from = "rel_abd") %>%
  mutate(ferment = ifelse(is.na(ferment), 0, 1),
         "ileal digesta fermented" = ifelse(is.na(`ileal digesta fermented`), 0, 1)) %>%
  mutate(set = case_when(ferment == 1 & `ileal digesta fermented` == 1 ~ "both",
                         ferment == 1 & `ileal digesta fermented` == 0 ~ "ferment",
                         ferment == 0 & `ileal digesta fermented` == 1 ~ "ileal digesta")) %>%
  group_by(set) %>%
  summarise(count = length(set), .groups = "drop")

Wconfusa_proteins_venn2 <- Wconfusa_proteins %>%
  mutate(abundance = case_when(
    proteinid %in% filter(Wconfusa_venn, ferment == 1 & `ileal digesta fermented` == 0)$proteinid ~ "ferment",
    proteinid %in% filter(Wconfusa_venn, ferment == 1 & `ileal digesta fermented` == 1)$proteinid ~ "both",
    proteinid %in% filter(Wconfusa_venn, ferment == 0 & `ileal digesta fermented` == 1)$proteinid ~ "ileal digesta",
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
  mutate(protein_name = ifelse(mean < 1.25, "other", protein_name)) %>%
  group_by(protein_name, type) %>%
  summarise(rel_abd = sum(rel_abd), .groups = "drop") %>%
  mutate(protein_name = factor(protein_name, levels = c(unique(protein_name)[-which(unique(protein_name)=="other")], "other")))

bar <- ggplot(Wconfusa_proteins_venn2, aes(x = type, y = rel_abd, fill = protein_name)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  labs(x = "") +
  scale_fill_manual(values = colors) +
  scale_y_continuous(limits = c(0,100.01), expand = c(0,0)) +
  labs(y = "Relative abundance (%)", fill = "Protein name") +
  guides(fill = guide_legend(ncol = 1)) +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10),
        legend.key.size = unit(10, "points"))

venn <- ggplot() +
  geom_circle(aes(x0 = 1.5, y0 = 0, r = 1.5), fill = "#33a02c", alpha = .5) +
  geom_circle(aes(x0 = 2.5, y0 = 0, r = 1.5), fill = "#e31a1c", alpha = .5) +
  annotate(geom = "text", x = 0.5, y = 0, label = Wconfusa_venn2$count[2], family = "arial") +
  annotate(geom = "text", x = 2, y = 0, label = Wconfusa_venn2$count[1], family = "arial") +
  annotate(geom = "text", x = 3.5, y = 0, label = Wconfusa_venn2$count[3], family = "arial") +
  annotate(geom = "text", x = 1, y = -2.25, label = "ferment", family = "arial") +
  annotate(geom = "text", x = 3, y = -2.25, label = "ileal digesta", family = "arial") +
  scale_x_continuous(limits = c(-0.1,4.1), expand = c(0,0)) +
  scale_y_continuous(limits = c(-3, 1.6), expand = c(0,0)) +
  theme_void()

figS8c <- (bar / venn) +
  plot_layout(heights = c(10,2), guides = "collect")


Wconfusa_proteins_cor <- Wconfusa_proteins %>%
  dplyr::select(sample_type, proteinid, rel_abd, protein_name, preferred_name) %>%
  group_by(proteinid) %>%
  filter(length(proteinid) == 2) %>%
  ungroup() %>%
  pivot_wider(names_from = sample_type, values_from = rel_abd) %>%
  rowwise() %>%
  mutate(cv = sd(c(ferment, `ileal digesta fermented`)) / mean(c(ferment, `ileal digesta fermented`))) %>%
  mutate(label = ifelse(cv > 1.1, preferred_name, "")) %>%
  mutate(label = case_when(proteinid == "MGYGPF1022_00067" ~ "tuf",
                           proteinid == "MGYGPF1022_01559" ~ "adhP",
                           .default = label))

cor.test(Wconfusa_proteins_cor$`ileal digesta fermented`, Wconfusa_proteins_cor$ferment)

figS8d <- ggplot(Wconfusa_proteins_cor, aes(x = `ileal digesta fermented`, y = ferment)) +
  geom_point(size = 2) +
  annotate("text", x = .5, y = 10, family = "arial", size = 4,
           label = expression(italic(P)~"< 0.001,"~"r = 0.76")) +
  geom_label_repel(aes(label = label), color = "black", show.legend = F, 
                   max.overlaps = Inf, box.padding = 0.5, min.segment.length = 0.1, max.time = 3, size = 2.5, 
                   segment.color = "grey30") +
  labs(x = "Rel. abundance ileal digesta (%)", y = "Rel. abundance ferment (%)") +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = colors)

# Differential abundance microbial KEGGs

kegg_norm_imp <- readRDS("clean/6_gut_kegg_long_norm_imp_intensity_filtered.RDS") 


filtered_df <- filter_ileum(kegg_norm_imp)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "ileal digesta",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS9a <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 5)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.35),
        legend.key.height = unit(10,"points"))

# faeces

filtered_df <- filter_faeces(kegg_norm_imp)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "faeces",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS9b <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 5)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.35),
        legend.key.height = unit(10,"points"))
# plot contribution of Ckimchii and Weissella to KOs

func_tax_combined <- readRDS("clean/6_gut_function_taxa_combined_long_norm_imp_rel_abd_filtered.RDS")

il_kos_sig <- c("K01478", "K00611", "K00926", "K03704", "K04077", "K04078", "K04086", "K13993", "K04043")
il_kos_sig_annotated <- annotate_keggs(il_kos_sig) %>%
  separate(symbol, into = "symbol", sep = ",")

func_tax_filtered <- func_tax_combined %>%
  filter_ileum() %>%
  left_join(meta %>% dplyr::select(-description), by = "sampleid") %>%
  filter(diet %in% c("FER", "FER+")) %>%
  separate_rows(kegg_ko) %>%
  mutate(kegg_ko = str_remove(kegg_ko, "ko:")) %>%
  filter(kegg_ko %in% il_kos_sig) %>%
  group_by(G, kegg_ko, proteinid) %>%
  summarise(rel_abd = mean(rel_abd), .groups = "drop") %>%
  mutate(G = ifelse(G %in% c("Companilactobacillus", "Weissella"), G, "other")) %>%
  group_by(G, kegg_ko) %>%
  summarise(rel_abd = sum(rel_abd)) %>%
  group_by(kegg_ko) %>%
  mutate(rel_abd = rel_abd/sum(rel_abd)*100) %>%
  ungroup() %>%
  left_join(il_kos_sig_annotated, by = "kegg_ko") %>%
  mutate(symbol = factor(symbol, levels = il_kos_sig_annotated$symbol),
         G = factor(G, levels = rev(c("Companilactobacillus", "Weissella", "other"))))

fig3f <- ggplot(func_tax_filtered, aes(x = symbol, y = G, fill = rel_abd)) +
  geom_tile(color = "snow4") +
  scale_x_discrete(guide = guide_axis(angle = 300)) +
  scale_fill_gradient(low = "white", high = "red", limits = c(0,100)) +
  coord_fixed() +
  labs(fill = "Share (%)") +
  theme(axis.title.x =element_blank(),
        axis.title.y = element_blank(),
        axis.line.x = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 10),
        legend.key.height = unit(10, "points"),
        legend.position = "bottom",
        legend.margin = margin(5,10,5,5)) 
 
# Host proteins

proteins_norm_imp <- readRDS("clean/6_gut_proteins_long_norm_imp_intensity_filtered.RDS") 

proteins_host <- proteins_norm_imp %>%
  filter(origin == "pig")
proteins_feed <- proteins_norm_imp %>%
  filter(origin %in% c("pea", "rape", "barley", "wheat"))

filtered_df <- filter_ileum(proteins_host) %>%
  mutate(proteinid = str_remove(proteinid, "[a-z]+.[A-Z0-9]+."))

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "ileal digesta",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

fig4a <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 3)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.075,.9),
        legend.key.height = unit(10,"points"))

# faeces

filtered_df <- filter_faeces(proteins_host) %>%
  mutate(proteinid = str_remove(proteinid, "[a-z]+.[A-Z0-9]+."))

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "faeces",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS10a <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 3)  +
  scale_color_manual(values = c("grey20", "red"), labels = c("q ≥ 0.05", "q < 0.05")) +
  scale_size_manual(values = c(0.5,1), labels = c("q ≥ 0.05", "q < 0.05")) +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.35),
        legend.key.height = unit(10,"points"))

# Pea proteins

filtered_df <- filter_ileum(proteins_feed)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "ileal digesta",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts and sig column in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER"))) %>%
    mutate(sig = case_when(sig == "sig" & str_detect(proteinid, "PEA") ~ "field pea",
                           sig == "sig" & str_detect(proteinid, "BRANA") ~ "rapeseed",
                           sig == "sig" & str_detect(proteinid, "WHEAT") ~ "wheat",
                           sig == "sig" & str_detect(proteinid, "HORVV") ~ "barley",
                           .default = "not sig")) %>%
    mutate(sig = factor(sig, levels = c("field pea", "rapeseed", "wheat", "barley", "not sig")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

fig4b <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 3)  +
  scale_color_manual(breaks = c("field pea", "rapeseed", "wheat", "barley"),
                     values = c("field pea"="#6a3d9a",  "rapeseed"="#cab2d6", "wheat"= "wheat", 
                                "barley"="#b15928", "not sig" ="grey20")) +
  scale_size_manual(breaks = c("field pea", "rapeseed", "wheat", "barley"),
                    values = c("field pea"=1, "rapeseed"=1, "wheat"=1,  "barley"=1, "not sig" =0.5)) +
  scale_x_continuous(expand = expansion(mult = 0)) +
  scale_y_continuous(expand = expansion(mult = c(0))) +
  labs(color = "Origin", size = "Origin") +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.3),
        legend.key.size = unit(10,"points"))

# faeces

filtered_df <- filter_faeces(proteins_feed)

edger_object <- create_edger_object(filtered_df, abundance_column = "intensity")

edger_results <- edger_analysis(edger_object = edger_object, selected_matrix = "faeces",
                                feature_column = colnames(filtered_df)[1])

edger_results <- create_table_sig_from_edger(edger_results = edger_results, feature_column = colnames(filtered_df)[1])

# change contrasts and sig column in edger results
for (i in 1:length(edger_results)) {
  table <- edger_results[[i]][["table_sig"]] %>%
    mutate(contrast = case_when(contrast == "diet2-diet1" ~ "ACD vs. CTL",
                                contrast == "diet3-diet1" ~ "FER vs. CTL",
                                contrast == "diet4-diet1" ~ "FER+ vs. CTL",
                                contrast == "diet3-diet2" ~ "FER vs. ACD",
                                contrast == "diet4-diet2" ~ "FER+ vs. ACD",
                                contrast == "diet4-diet3" ~ "FER+ vs. FER"),
           contrast = factor(contrast, 
                             levels = c("ACD vs. CTL", "FER vs. CTL", "FER+ vs. CTL", 
                                        "FER vs. ACD", "FER+ vs. ACD", "FER+ vs. FER"))) %>%
    mutate(sig = case_when(sig == "sig" & str_detect(proteinid, "PEA") ~ "field pea",
                           sig == "sig" & str_detect(proteinid, "BRANA") ~ "rapeseed",
                           sig == "sig" & str_detect(proteinid, "WHEAT") ~ "wheat",
                           sig == "sig" & str_detect(proteinid, "HORVV") ~ "barley",
                           .default = "not sig")) %>%
    mutate(sig = factor(sig, levels = c("field pea", "rapeseed", "wheat", "barley", "not sig")))
  edger_results[[i]][["table_sig"]] <- table # safe table to list for later
}

figS10b <- create_volcano_plot_from_edger(edger_results = edger_results, title = "", no_label = 3)  +
  scale_color_manual(breaks = c("field pea", "rapeseed", "wheat", "barley"),
                     values = c("field pea"="#6a3d9a",  "rapeseed"="#cab2d6", "wheat"= "wheat", 
                                "barley"="#b15928", "not sig" ="grey20")) +
  scale_size_manual(breaks = c("field pea", "rapeseed", "wheat", "barley"),
                    values = c("field pea"=1, "rapeseed"=1, "wheat"=1,  "barley"=1, "not sig" =0.5)) +
  labs(color = "Origin", size = "Origin") +
  guides(color=guide_legend(ncol=1, title.position = "top"),
         size=guide_legend(ncol=1, title.position = "top")) +
  theme(plot.title = element_blank(),
        legend.position = c(.925,.3),
        legend.key.size = unit(10,"points"))


fig3 <- (((free(fig3a) | fig3b) + plot_layout(widths = c(1,1))) /
  ((free(fig3d) | fig3f) + plot_layout(widths = c(2,1))) /
  (fig3e)) +
  plot_layout(heights = c(6,2,16)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", "e"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"))

ggsave(filename= "96_fig3.jpeg",
       plot = fig3,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

ggsave(filename= "96_fig3.eps",
       plot = fig3,
       device= "eps", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)


fig4 <- (fig4a / fig4b)+
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_fig4.jpeg",
       plot = fig4,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)

ggsave(filename= "96_fig4.eps",
       plot = fig4,
       device= "eps", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)


figS5 <- ((free(((figS5a | figS5b) + plot_layout(widths = c(2,1))))) /
  ((free(figS5d) | fig3c) + plot_layout(widths= c(2,1))) /
  (free((free(figS5c, type = "label") | figS5e)+ plot_layout(widths=c(2,1))))) +
  plot_layout(heights = c(12, 8, 14)) +
  plot_annotation(tag_levels = list(c("", "", "", "a", "b", "c", "d", "e", "f"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS5.jpeg",
       plot = figS5,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

figS6 <- figS6a / 
  figS6b +
  plot_layout(heights = c(3,3,1)) +
  plot_annotation(tag_levels = list(c("a", "", "", "", "", "b"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial")) 

ggsave(filename= "96_figS6.jpeg",
       plot = figS6,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)

figS7 <- free(figS7a | figS7b) /
  figS7c /
  figS7d +
  plot_layout(heights = c(4,3,3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS7.jpeg",
       plot = figS7,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)


figS8 <-free(figS8a) /
  free(figS8c) /
  (figS8b | figS8d) +
  plot_layout(heights = c(3,3,2)) +
  plot_annotation(tag_levels = list(c("a", "", "b", "", "c", "d"))) &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS8.jpeg",
       plot = figS8,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 25,
       scale=1,
       dpi=1000)

figS9 <- (figS9a / figS9b) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS9.jpeg",
       plot = figS9,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)

figS10 <- (figS10a / figS10b)+
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = "arial"),
        plot.margin = margin(0,0,0,0))

ggsave(filename= "96_figS10.jpeg",
       plot = figS10,
       device= "jpeg", 
       path = "plots", 
       units = "cm", 
       width = 20,
       height = 20,
       scale=1,
       dpi=1000)
