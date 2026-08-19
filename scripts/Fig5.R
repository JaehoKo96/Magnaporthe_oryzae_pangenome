library(here)
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(scales)
library(svglite)
library(tidyverse)
library(patchwork)

set.seed(11235)

svglite("Fig5.svg", width = 17, height = 18)

common_theme <- theme_bw() + theme(
  axis.text.x      = element_text(size = 20, face = "bold", color = "black"),
  axis.text.y      = element_text(size = 20, face = "bold", color = "black"),
  axis.title.x     = element_text(size = 20, face = "bold", color = "black", margin = margin(t = 10)),
  axis.title.y     = element_text(size = 20, face = "bold", color = "black", margin = margin(r = 10)),
  panel.background = element_rect(fill = "white", color = NA),
  plot.background  = element_rect(fill = "white", color = NA),
  panel.border     = element_rect(color = "black", fill = NA, linewidth = 2), # 외곽선 두께 2
  panel.grid       = element_blank(), # 그래프 내부 격자 완벽 제거
  plot.title       = element_text(size = 30, face = "bold", hjust = -0.05), # 타이틀 30pt Bold
  legend.position  = "none"
)

my_colors <- c("MoO" = "#ff61bf", "MoT" = "#00a8ff", "MoE" = "#f9756d")
my_comparisons <- list(c("MoO", "MoT"), c("MoO", "MoE"), c("MoT", "MoE"))


## Pan/Core Curve (MoO, MoT, MoE)
get_spec_df <- function(file_path, total_ogs, group_name) {
  pan_data <- as.matrix(read.table(file_path, header = TRUE, row.names = 1))
  pan_data <- t(pan_data)
  
  # Pan-genome
  pan_curve <- specaccum(pan_data, method = "random")
  pan_perm  <- as.data.frame(pan_curve$perm)
  colnames(pan_perm) <- paste0("Genome_", 1:ncol(pan_perm))
  pan_long  <- pan_perm %>% 
    mutate(Sites = row_number()) %>% 
    pivot_longer(-Sites, names_to = "Perm", values_to = "Count") %>% 
    mutate(Group = group_name, Type = "Pan")
  
  # Core-genome
  core_data <- 1 - pan_data
  core_curve <- specaccum(core_data, method = "random")
  core_perm  <- total_ogs - as.data.frame(core_curve$perm)
  colnames(core_perm) <- paste0("Genome_", 1:ncol(core_perm))
  core_long  <- core_perm %>% 
    mutate(Sites = row_number()) %>% 
    pivot_longer(-Sites, names_to = "Perm", values_to = "Count") %>% 
    mutate(Group = group_name, Type = "Core")
  
  bind_rows(pan_long, core_long)
}

df_moo <- get_spec_df(here("data", "orthologues_pav_moo.tsv"), 14124, "MoO")
df_mot <- get_spec_df(here("data", "orthologues_pav_mot.tsv"), 13902, "MoT")
df_moe <- get_spec_df(here("data", "orthologues_pav_moe.tsv"), 13662, "MoE")
df_curve_all <- bind_rows(df_moo, df_mot, df_moe)

p_a <- ggplot(df_curve_all, aes(x = Sites, y = Count, fill = Group, color = Group)) +
  geom_boxplot(
    aes(group = interaction(Sites, Group, Type)),
    outlier.shape = NA,
    alpha = 0.6,
    linewidth = 0.2,
    fatten = 4
  ) +
  scale_fill_manual(values = my_colors) +
  scale_color_manual(values = my_colors) +
  scale_x_continuous(breaks = seq(0, 200, by = 50), limits = c(0, 205), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(breaks = seq(9000, 14000, by = 1000), labels = comma, limits = c(9000, 14200)) +
  labs(title = "a", x = "Number of genomes", y = "Number of genes") +
  common_theme


## Number of Accessory Orthologue Genes
df1 <- read.csv(here("data", "number_of_accessory_per_isolate.csv"), header = FALSE, col.names = c("Pathotype", "Count"))
df1$Pathotype <- factor(df1$Pathotype, levels = c("MoO", "MoT", "MoE"))

p_b <- ggplot(df1, aes(x = Pathotype, y = Count, fill = Pathotype)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, color = "black", linewidth = 1, alpha = 0.7) + 
  stat_summary(fun = mean, geom = "point", shape = 4, size = 3.5, stroke = 2, color = "black") +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(breaks = seq(1000, 2000, by = 200), labels = comma, limits = c(1000, 2050)) +
  labs(title = "b", x = "Pathotype", y = "Number of accessory genes") +
  common_theme +
  stat_compare_means(comparisons = my_comparisons,
                     method = "wilcox.test",
                     p.adjust.method = "bonferroni",
                     label = "p.signif",
                     hide.ns = FALSE,
                     verbose = FALSE,
                     label.y = c(1750, 1950, 1850),
                     tip.length = 0,
                     size = 7,
                     fontface = "bold")


## Jaccard similarity
df2 <- read.csv(here("data", "jaccard_distance.csv"), header = FALSE, col.names = c("Pathotype", "Distance"))
df2$Pathotype <- factor(df2$Pathotype, levels = c("MoO", "MoT", "MoE"))

p_c <- ggplot(df2, aes(x = Pathotype, y = Distance, fill = Pathotype)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, color = "black", linewidth = 1, alpha = 0.7) + 
  stat_summary(fun = mean, geom = "point", shape = 4, size = 3.5, stroke = 2, color = "black") +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(breaks = c(0.8, 0.85, 0.9, 0.95, 1.0),
                     labels = c("0.8", "0.85", "0.9", "0.95", "1.0"),
                     limits = c(0.8, 1.03)) +
  labs(title = "c", x = "Pathotype", y = "Jaccard similarity") +
  common_theme +
  stat_compare_means(comparisons = my_comparisons,
                     method = "wilcox.test",
                     p.adjust.method = "bonferroni",
                     label = "p.signif",
                     hide.ns = FALSE,
                     verbose = FALSE,
                     label.y = c(0.99, 1.01, 1.00),
                     tip.length = 0,
                     size = 7,
                     fontface = "bold")


## Function Categories of Accessory Orthologue Genes
my_custom_titles <- c(
  "gene_counts_tf_moo_mot_moe.tsv"                         = "Transcription Factor",
  "gene_counts_effector_moo_mot_moe.tsv"                   = "Effector",
  "gene_counts_transporter_channel_moo_mot_moe.tsv"        = "Transporter / Channel",
  "gene_counts_kinase_phosphatase_moo_mot_moe.tsv"         = "Kinase / Phosphatase",
  
  "gene_counts_nucleic_acid_processing_moo_mot_moe.tsv"    = "Nucleic Acid Processing",
  "gene_counts_protease_moo_mot_moe.tsv"                   = "Protease / Peptidase",
  "gene_counts_gh_moo_mot_moe.tsv"                         = "Glycoside Hydrolase (GH)",
  "gene_counts_ribosomal_translation_moo_mot_moe.tsv"      = "Ribosomal / Translation",
  
  "gene_counts_cytoskeleton_moo_mot_moe.tsv"               = "Cytoskeleton",
  "gene_counts_ubiquitin_proteasome_moo_mot_moe.tsv"       = "Ubiquitin / Proteasome",
  "gene_counts_cell_wall_binding_moo_mot_moe.tsv"          = "Cell Wall / Binding",
  "gene_counts_autophagy_cellular_process_moo_mot_moe.tsv" = "Autophagy / Cellular Process"
)

df_list <- lapply(names(my_custom_titles), function(f) {
  file_path <- here("data", f)
  if (file.exists(file_path)) {
    temp_df <- read.table(file_path, sep = "\t", header = FALSE, col.names = c("Group", "Value"))
    temp_df$Category <- my_custom_titles[[f]]
    return(temp_df)
  } else {
    return(NULL)
  }
})

df_all <- do.call(rbind, df_list)
df_all$Group <- factor(df_all$Group, levels=c("MoO", "MoT", "MoE"))
df_all$Category <- factor(df_all$Category, levels = unname(my_custom_titles))

p_d <- ggplot(df_all, aes(x=Group, y=Value, fill=Group)) +
  geom_boxplot(width = 0.5, color="black", linewidth = 0.8, outlier.shape=NA) +
  scale_fill_manual(values=my_colors) +
  stat_summary(fun=mean, geom="point", shape=4, size=3, color="black", stroke=2) +
  stat_compare_means(comparisons = list(c("MoO", "MoT"), c("MoO", "MoE"), c("MoT", "MoE")), 
                     method = "wilcox.test", 
                     p.adjust.method = "bonferroni",
                     label = "p.signif", 
		     tip.length = 0,
                     size = 7,
                     fontface = "bold",
                     step.increase = 0.12) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.22))) +
  facet_wrap(~ Category, ncol=4, nrow=3, scales="free_y") +
  labs(title = "d", x = "Pathotype", y = "Gene count") +
  common_theme +
  theme(
    strip.text = element_text(size=17, face="bold", color="black"),
    strip.background = element_rect(color="black", fill="#f0f0f0", linewidth = 1.5)
  )


## Final Plot
top_row <- (p_a | p_b | p_c) + plot_layout(widths = c(1, 1, 1))

combined_plot <- top_row / p_d + 
  plot_layout(heights = c(1, 2.2)) & 
  theme(plot.margin = margin(10, 10, 10, 10))

print(combined_plot)
dev.off()


## Statistics
cat("Stats for Accessory Genes Count")
print(compare_means(Count ~ Pathotype, data = df1, method = "wilcox.test", p.adjust.method = "bonferroni"))

cat("Stats for Jaccard Similarity")
print(compare_means(Distance ~ Pathotype, data = df2, method = "wilcox.test", p.adjust.method = "bonferroni"))
