library(here)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(scales)
library(svglite)
library(patchwork)

make_boxplot <- function(file_path, variant_name) {
  data <- read.csv(file_path, header = FALSE, col.names = c("Trait", "Value"))
  data$Trait <- factor(data$Trait, levels = c("ref", "graph"))
  custom_colors <- c("ref" = "#2166AC", "graph" = "#D1E5F0")
  
  stat_res <- compare_means(Value ~ Trait, data = data, 
                            method = "wilcox.test", 
                            p.adjust.method = "bonferroni")
  print(paste("P-value for", variant_name))
  print(stat_res$p.adj)
  
  p <- ggplot(data, aes(x = Trait, y = Value)) +
    geom_boxplot(outlier.shape = NA, fill = custom_colors, color = "black", linewidth = 2) +
    stat_summary(fun = mean, geom = "point", shape = 4, size = 4, stroke = 2, color = "black") +
    labs(y = paste("Number of", variant_name)) +
    
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0.05, 0.20))) + 
    theme(
      axis.title.x      = element_blank(),
      axis.title.y      = element_text(size = 20, face = "bold", color = "black"),
      axis.text.x       = element_text(size = 20, face = "bold", color = "black", angle = 0, hjust = 0.5),
      axis.text.y       = element_text(size = 20, face = "bold", color = "black"),
      axis.ticks        = element_line(linewidth = 2, color = "black"),
      axis.ticks.length = unit(3, "mm"),
      panel.background  = element_rect(fill = "white", color = "black"),
      plot.background   = element_rect(fill = "white"),
      panel.border      = element_rect(color = "black", fill = NA, linewidth = 2),
      panel.grid        = element_blank(),
      plot.title        = element_text(size = 20, face = "bold", hjust = 0.5)
    ) +
    stat_compare_means(comparisons = list(c("ref", "graph")),
                       method = "wilcox.test",
                       p.adjust.method = "bonferroni",
                       label = "p.signif",
                       hide.ns = FALSE,
                       verbose = FALSE,
                       tip.length = 0,
                       size = 10)
  
  return(p)
}

plot_SNP     <- make_boxplot(here("data", "number_of_snp.csv"), "SNPs")
plot_INS     <- make_boxplot(here("data", "number_of_ins.csv"), "INSs")
plot_DEL     <- make_boxplot(here("data", "number_of_del.csv"), "DELs")
plot_SV_INS  <- make_boxplot(here("data", "number_of_sv_ins.csv"), "SV INSs")
plot_SV_DEL  <- make_boxplot(here("data", "number_of_sv_del.csv"), "SV DELs")

plot_SNP    <- plot_SNP    + labs(tag = "a")
plot_INS    <- plot_INS    + labs(tag = "b")
plot_DEL    <- plot_DEL    + labs(tag = "c")
plot_SV_INS <- plot_SV_INS + labs(tag = "d")
plot_SV_DEL <- plot_SV_DEL + labs(tag = "e")

svglite("FigS1.svg", width = 17, height = 5)

combined_plot <- plot_SNP + plot_INS + plot_DEL + plot_SV_INS + plot_SV_DEL +
  plot_layout(ncol = 5) &
  theme(
    plot.tag = element_text(
      size = 40,
      face = "bold",
      color = "black"
    ),
    plot.tag.position = c(0.03, 0.95)
  )

print(combined_plot)
dev.off()
