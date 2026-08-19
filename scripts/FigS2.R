library(here)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(svglite)
library(patchwork)

pseudo_log_trans <- function() {
  trans_new(
    name = "pseudo_log",
    transform = function(x) log10(x + 1),
    inverse = function(x) (10^x) - 1
  )
}

log_breaks <- c(1,10,100,1000,10000,100000,1000000)
log_labels <- c(1,10,expression(10^2),expression(10^3),expression(10^4),expression(10^5),expression(10^6))
log_ybreaks <- c(0,1,10,100,1000,10000,100000)
log_ylabels <- c(0,1,10,expression(10^2),expression(10^3),expression(10^4),expression(10^5))


del <- read.csv(here("data", "length_distribution_del_assembly.csv")) %>% mutate(Source = "ref")
del_graph <- read.csv(here("data", "length_distribution_del_graph.csv")) %>% mutate(Source = "graph")
del_all <- bind_rows(del_graph, del) %>%
  group_by(Source) %>%
  complete(Size = full_seq(Size, 1), fill = list(Count = 0)) %>%
  ungroup()

ins <- read.csv(here("data", "length_distribution_ins_assembly.csv")) %>% mutate(Source = "ref")
ins_graph <- read.csv(here("data", "length_distribution_ins_graph.csv")) %>% mutate(Source = "graph")
ins_all <- bind_rows(ins_graph, ins) %>%
  group_by(Source) %>%
  complete(Size = full_seq(Size, 1), fill = list(Count = 0)) %>%
  ungroup()
ins_all2 <- ins_all %>% mutate(Size_rev = -log10(Size))

custom_colors <- c("ref" = "#2166AC", "graph" = "#D1E5F0")
common_theme <- theme(
  axis.title.x      = element_text(size = 20, face = "bold", color = "black"),
  axis.title.y      = element_text(size = 20, face = "bold", color = "black"),
  axis.text.x       = element_text(size = 20, face = "bold", color = "black"),
  axis.text.y       = element_text(size = 20, face = "bold", color = "black"),
  axis.ticks        = element_line(linewidth = 2, color = "black"),
  axis.ticks.length = unit(3, "mm"),
  panel.background  = element_rect(fill = "white", color = "white"),
  panel.border      = element_rect(color = "black", fill = NA, linewidth = 2),
  plot.background   = element_rect(fill = "white"),
  legend.position   = "none"
)


p_ins <- ggplot(ins_all2, aes(x = Size_rev, y = Count, color = Source)) +
  geom_line(linewidth = 2) +
  scale_color_manual(values = custom_colors) +
  scale_x_continuous(
    breaks = -log10(log_breaks),
    labels = log_labels
  ) +
  scale_y_continuous(
    trans = pseudo_log_trans(),
    breaks = log_ybreaks,
    labels = log_ylabels
  ) +
  labs(x = "Insertions", y = "Number of INDEL alleles") +
  common_theme

p_del <- ggplot(del_all, aes(x = Size, y = Count, color = Source)) +
  geom_line(linewidth = 2) +
  scale_color_manual(values = custom_colors) +
  scale_x_log10(breaks = log_breaks, labels = log_labels) +
  scale_y_continuous(
    trans = pseudo_log_trans(),
    breaks = log_ybreaks,
    labels = log_ylabels,
    position = "right"
  ) +
  labs(x = "Deletions", y = "") +
  common_theme +
  theme(
	axis.text.y.right = element_blank()
  )


svglite("FigS2.svg", width = 17, height = 5)
combined_plot <- p_ins + p_del + plot_layout(ncol = 2)
print(combined_plot)
dev.off()
