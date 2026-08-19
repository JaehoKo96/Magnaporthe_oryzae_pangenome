library(here)
library(ggplot2)
library(stringr)
library(ggpubr)
library(dplyr)
library(patchwork)
library(svglite)

options(scipen = 999)
colors <- c("Intra-pathotype" = "#8DA0CB", "Inter-pathotype" = "#FC8D62")
svglite("FigS4.svg", width = 8.5, height = 8.5)
data <- read.csv(here("data", "ani_values.txt"), header = FALSE, col.names = c('Type', 'ANI'))

p <- ggplot(data, aes(x = Type, y = ANI, fill = Type)) +
  geom_boxplot(linewidth = 2, color = "black") +
  labs(y = "ANI value") +
  scale_x_discrete(limits = c("Intra-pathotype", "Inter-pathotype")) +
  theme(
    axis.text.x       = element_text(size = 20, face = "bold", color = "black"),
    axis.text.y       = element_text(size = 20, face = "bold", color = "black"),
    axis.title.y      = element_text(size = 20, face = "bold", color = "black"),
    axis.title.x      = element_blank(),
    axis.ticks        = element_line(linewidth = 2, color = "black"),
    axis.ticks.length = unit(3, "mm"),
    panel.background  = element_rect(fill = "white", color = "black"),
    plot.background   = element_rect(fill = "white"),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 2),
    panel.grid        = element_blank(),
    plot.title        = element_text(hjust = 0.5, size = 20, face = "bold"),
    legend.position   = "none"
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 4,
    size = 6,
    stroke = 2,
    color = "black"
  ) +
  stat_compare_means(comparisons = list(c("Intra-pathotype", "Inter-pathotype")),
                     method = "wilcox.test",
                     p.adjust.method = "bonferroni",
                     label = "p.signif",
                     hide.ns = FALSE,
                     verbose = FALSE,
		     tip.length = 0,
                     label.y = 100,
                     size = 10,
                     bracket.size = 2,
                     na.rm = TRUE
  ) +
  scale_y_continuous(
    limits = c(98.5, 100.2),
    breaks = seq(98.5, 100, by = 0.5)
  ) +
  scale_fill_manual(values = colors)

print(p)
dev.off()


## Statistics
test_result <- wilcox.test(data$ANI ~ data$Type)
p_values <- test_result$p.value
print(paste("p-value:", p_values))
print(test_result)

test_result_exact <- wilcox.test(data$ANI ~ data$Type, exact = FALSE)
p_value_exact <- test_result_exact$p.value
print(sprintf("Exact=FALSE p-value: %.3e", p_value_exact))
