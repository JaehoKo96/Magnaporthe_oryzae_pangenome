library(here)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(scales)
library(svglite)
library(tidyverse)
library(patchwork)

svglite("Fig4.svg", width = 17, height = 14)

common_theme <- theme(
  axis.text.x      = element_text(angle = 0, hjust = 0.5, size = 20, face = "bold", color = "black"),
  axis.text.y      = element_text(size = 20, face = "bold", color = "black"),
  axis.title.x     = element_text(size = 20, face = "bold", color = "black", margin = margin(t = 10)),
  axis.title.y     = element_text(size = 20, face = "bold", color = "black", margin = margin(r = 10)),
  panel.background = element_rect(fill = "white", color = NA),
  plot.background  = element_rect(fill = "white", color = NA),
  panel.border     = element_rect(color = "black", fill = NA, linewidth = 2),
  plot.title       = element_text(size = 30, face = "bold", hjust = -0.05)
)

custom_colors <- c("Core"="#2166AC", "Softcore"="#67A9CF", "Accessory"="#D1E5F0", "Singleton"="#F4A582")


## Protein Length
data_1 <- read.csv(here("data", "protein_length.csv"), header = FALSE, col.names = c("Trait", "Length"))
trait_order_1 <- c("Core", "Softcore", "Accessory", "Singleton")
data_1$Trait <- factor(data_1$Trait, levels = trait_order_1)

mean_length <- data_1 %>% 
  group_by(Trait) %>% 
  summarise(Mean_Length = mean(Length, na.rm = TRUE))
cat("Protein Length Mean Values")
print(as.data.frame(mean_length))

p1 <- ggplot(data_1, aes(x = Trait, y = Length)) +
  geom_boxplot(outlier.shape = NA, fill = custom_colors, color = "black", width = 0.5, linewidth = 1) +
  stat_summary(fun = mean, geom = "point", shape = 4, size = 3.5, stroke = 2, color = "black") +
  labs(title = "a", x = "", y = "Protein length") +
  scale_y_continuous(breaks = c(0, 600, 1200, 1800),
                     labels = comma,
                     limits = c(0, 1800)) +
  common_theme +
  theme(axis.title.y = element_text(size = 20, face = "bold", color = "black", margin = margin(r = 5))) +
  stat_compare_means(comparisons = list(c("Core", "Softcore"), c("Core", "Accessory"), c("Core", "Singleton"),
                                        c("Softcore", "Accessory"), c("Softcore", "Singleton"), c("Accessory", "Singleton")),
                     method = "wilcox.test",
                     p.adjust.method = "bonferroni",
                     label = "p.signif",
                     hide.ns = FALSE,
                     verbose = FALSE,
                     label.y = c(1200, 1300, 1400, 1000, 1100, 900),
                     tip.length = 0,
                     size = 7)


## dN/dS Ratio
data_2 <- read.csv(here("data", "dnds.csv"), header = FALSE, col.names = c("Trait", "dNdS"))
trait_order_2 <- c("Core", "Softcore", "Accessory")
data_2$Trait <- factor(data_2$Trait, levels = trait_order_2)

mean_dNdS <- data_2 %>% 
  group_by(Trait) %>% 
  summarise(Mean_dNdS = mean(dNdS, na.rm = TRUE))
cat("dN/dS Ratio Mean Values")
print(as.data.frame(mean_dNdS))

p2 <- ggplot(data_2, aes(x = Trait, y = dNdS)) +
  geom_boxplot(outlier.shape = NA, fill = custom_colors[1:3], color = "black", width = 0.5, linewidth = 1) +
  stat_summary(fun = mean, geom = "point", shape = 4, size = 3.5, stroke = 2, color = "black") +
  labs(title = "b", x = "", y = "dN/dS ratio") +
  scale_y_continuous(breaks = c(0, 0.5, 1, 1.5, 2),
                     labels = c(0, 0.5, 1, 1.5, 2),
                     limits = c(0, 2)) +
  common_theme +
  geom_hline(yintercept = 1, linetype = "dashed", color = "darkgray", linewidth = 1) +
  stat_compare_means(comparisons = list(c("Core", "Softcore"), c("Softcore", "Accessory"), c("Core", "Accessory")),
                     method = "wilcox.test",
                     p.adjust.method = "bonferroni",
                     label = "p.signif",
                     hide.ns = FALSE,
                     verbose = FALSE,
                     label.y = c(0.5, 0.8, 0.9),
                     tip.length = 0,
                     size = 7)


## Function Stacked Bar Plot
df_3 <- read.csv(here("data", "function_count.csv"), header = TRUE)

df_long_3 <- df_3 %>%
  pivot_longer(cols = c(Core, Softcore, Accessory, Singleton),
               names_to = "Category",
               values_to = "Count")

type_order <- df_long_3 %>%
  group_by(Type) %>%
  summarise(Total = sum(Count)) %>%
  arrange(Total) %>%
  pull(Type)

df_long_3$Type <- factor(df_long_3$Type, levels = type_order)
df_long_3$Category <- factor(df_long_3$Category, levels = c("Singleton", "Accessory", "Softcore", "Core"))
legend_order <- c("Core", "Softcore", "Accessory", "Singleton")

p3 <- ggplot(df_long_3, aes(x = Type, y = Count, fill = Category)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.5) +
  coord_flip() +
  scale_fill_manual(values = custom_colors, breaks = legend_order) +
  scale_y_continuous(labels = comma,
                     breaks = seq(0, 2000, by = 500),
                     limits = c(0, 2050),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "c", x = NULL, y = "Gene Count") +
  common_theme +
  theme(
    legend.position      = c(0.85, 0.28),
    legend.background    = element_rect(fill = "white", color = "black", linewidth = 1),
    legend.title         = element_blank(),
    legend.text          = element_text(size = 20, face = "bold"),
    legend.key.size      = unit(0.7, "cm")
  )


## Final Plot
top_row <- p1 + p2 + plot_layout(widths = c(4, 3))
combined_plot <- top_row / p3 + 
  plot_layout(heights = c(1, 1)) & 
  theme(plot.margin = margin(10, 10, 10, 10))
print(combined_plot)
dev.off()


## Statistics
cat("Adjusted P-values for Protein Length")
results_1 <- list()
u_traits_1 <- unique(data_1$Trait)
for (i in 1:length(u_traits_1)) {
  for (j in i:length(u_traits_1)) {
    if (i != j) {
      t1 <- u_traits_1[i]; t2 <- u_traits_1[j]
      p_val <- wilcox.test(data_1$Length[data_1$Trait == t1], data_1$Length[data_1$Trait == t2])$p.value
      results_1[[paste(t1, "vs", t2)]] <- p_val
    }
  }
}
print(as.list(p.adjust(unlist(results_1), method = "bonferroni")))

cat("Adjusted P-values for dN/dS")
results_2 <- list()
u_traits_2 <- unique(data_2$Trait)
for (i in 1:length(u_traits_2)) {
  for (j in i:length(u_traits_2)) {
    if (i != j) {
      t1 <- u_traits_2[i]; t2 <- u_traits_2[j]
      p_val <- wilcox.test(data_2$dNdS[data_2$Trait == t1], data_2$dNdS[data_2$Trait == t2])$p.value
      results_2[[paste(t1, "vs", t2)]] <- p_val
    }
  }
}
print(results_2)
