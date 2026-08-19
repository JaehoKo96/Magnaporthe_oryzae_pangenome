library(here)
library(ComplexHeatmap)
library(svglite)
library(grid)
library(vegan)
library(dplyr)

set.seed(11235)
svglite("Fig3.svg", width = 17, height = 10)

raw <- read.csv(here("data", "orthologues_pav.tsv"), header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
pav <- raw[, -1]
pav[] <- lapply(pav, as.numeric)
data_mat <- as.matrix(pav)
rownames(data_mat) <- raw$Orthogroup
pan_data <- t(data_mat)


## Orhogroup Presence and Absence Heatmap
pav_sum <- rowSums(pav)
Type <- ifelse(pav_sum == 280, "Core",
        ifelse(pav_sum >= 266, "Softcore",
        ifelse(pav_sum >= 2, "Accessory", "Singleton")))

split <- factor(Type, levels = c("Core", "Softcore", "Accessory", "Singleton"))

host_data <- read.table(here("data", "host.txt"), header = FALSE, sep = "\t", stringsAsFactors = FALSE)
host <- host_data$V2[match(rownames(pan_data), host_data$V1)]
host_order <- c("Oryza", "Triticum", "Eleusine", "Setaria", "Lolium", 
                "Urochloa", "Eragrostis", "Panicum", "Leersia", "Stenotaphrum", "Cenchrus")
host <- factor(host, levels = host_order)

host_colors <- c(
  "Eleusine"="#f9756d", "Eragrostis"="#d69100", "Cenchrus"="#6fb000",
  "Setaria"="#00b813", "Stenotaphrum"="#00bd60", "Urochloa"="#00c08e",
  "Panicum"="#00c0b4", "Triticum"="#00a8ff", "Lolium"="#bc81ff",
  "Oryza"="#ff61bf", "Leersia"="#ff6a9a"
)

left_ha <- rowAnnotation(
  Host = host,
  col = list(Host = host_colors),
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    Host = list(
      title = "Host",
      title_gp = gpar(fontsize = 20, fontface = "bold"),
      labels_gp = gpar(fontface = "italic", fontsize = 20)
    )
  )
)

type_colors <- c("Core"="#2166AC", "Softcore"="#67A9CF", "Accessory"="#D1E5F0", "Singleton"="#F4A582")

ha <- HeatmapAnnotation(
  Type = anno_block(
    gp = gpar(fill = type_colors, col = NA),
    height = unit(1.0, "cm")
  ),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  pan_data,
  name = "PAV",
  col = c("0"="#B2182B", "1"="#2166AC"),
  column_split = split,
  column_title = NULL,
  top_annotation = ha,
  left_annotation = left_ha,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  clustering_distance_rows = "binary",
  clustering_method_rows = "ward.D2",
  border = FALSE,
  use_raster = TRUE,
  raster_quality = 3,
  heatmap_legend_param = list(
    title = "PAV",
    title_gp = gpar(fontsize = 20, fontface = "bold"),
    labels_gp = gpar(fontsize = 20),
    at = c(1, 0),
    labels = c("Present", "Absent")
  )
)

plot.new()
grid.newpage()
pushViewport(viewport(x = unit(4.2, "inches"), y = unit(5, "inches"), 
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right", newpage = FALSE)
grid.text("a", x = unit(0.05, "npc"), y = unit(1.08, "npc"), gp = gpar(fontsize = 30, fontface = "bold"))
popViewport()


## Pangenome Accumulation Curve
par(omi = c(0, 0, 0, 0), mai = c(2.0, 1.8, 2.0, 0.5), fig = c(0.48, 1.0, 0.0, 1.0), new = TRUE)
x <- seq(1, 280, by = 1)
y <- rnorm(length(x))
plot(x, y, col = "white", xlab = "", ylab = "", yaxt = "n", xaxt = "n", 
     ylim = c(8000, 16000), xlim = c(0, 280), xaxs = "i")

axis(side = 2, at = seq(8000, 16000, by = 2000), las = 1, 
     labels = format(seq(8000, 16000, by = 2000), big.mark = ','), 
     cex.axis = 1.4, font.axis = 2)
axis(side = 1, at = seq(0, 280, by = 70), labels = format(seq(0, 280, by = 70)), 
     cex.axis = 1.4, font.axis = 2)

mtext("Number of genomes", side = 1, line = 4.0, cex = 1.4, font = 2)
mtext("Number of genes", side = 2, line = 4.8, cex = 1.4, font = 2)
box(lwd = 2, col = "black")
mtext("b", side = 3, line = 1.8, at = -35, cex = 2.3, font = 2)

# Pangenome curve
pangenome_curve <- specaccum(pan_data, method = "random")
boxplot(pangenome_curve, col = adjustcolor("black", alpha.f = 0.6), 
        medcol = "black", border = adjustcolor("black", alpha.f = 0.2), 
        outline = FALSE, add = TRUE)

# Coregenome curve
one_matrix <- matrix(1, nrow = nrow(pan_data), ncol = ncol(pan_data))
core_data <- one_matrix - pan_data
coregenome_curve <- specaccum(core_data, method = "random")
coregenome_curve$perm <- 15811 - coregenome_curve$perm
coregenome_curve$richness <- 15811 - coregenome_curve$richness

boxplot(coregenome_curve, col = adjustcolor("red", alpha.f = 0.6), 
        medcol = "red", border = adjustcolor("red", alpha.f = 0.2), 
        outline = FALSE, add = TRUE)


## Check Open/Closed Pangenome
par(fig = c(0.73, 0.96, 0.36, 0.67), new = TRUE, mai = c(0.6, 0.7, 0.1, 0.1))

pangenome <- pangenome_curve
pangenome$newgenes <- c(pangenome$richness[1], diff(pangenome$richness))

plot(1, type = "n", xlim = c(1, 280), ylim = c(0, 500), 
     axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")

rect(xleft = 1:280 - 0.5, ybottom = 0, xright = 1:280 + 0.5, ytop = pangenome$newgenes, 
     col = "orange", border = "orange")

axis(1, at = c(1, 100, 200, 280), labels = c("1", "100", "200", "280"), 
     cex.axis = 1.3, font.axis = 2, padj = 0.2)
axis(2, at = c(0, 200, 400), labels = c("0", "200", "400"), 
     las = 1, cex.axis = 1.3, font.axis = 2)
box(lwd = 2, col = "black")
mtext("Number of genomes", side = 1, line = 2.8, cex = 1.3, font = 2)
mtext("New genes", side = 2, line = 3.0, cex = 1.3, font = 2)


## Model Fitting
options(digits = 8)

cat("Pan-genome equation")
pangenomes <- pangenome_curve$sites
pangenes <- pangenome_curve$richness
k_init <- mean(pangenes)
pan_heaps_model <- nls(pangenes ~ k * pangenomes^alpha, start = list(k = k_init, alpha = 1))
print(summary(pan_heaps_model))

cat("Core-genome equation")
coregenomes <- coregenome_curve$sites
coregenes <- coregenome_curve$richness
g_init <- mean(coregenes)
core_heaps_model <- nls(coregenes ~ g + k * exp(-coregenomes / t), start = list(g = g_init, k = 5000, t = 100))
print(summary(core_heaps_model))

cat("New genes equation")
newgenomes <- pangenome$sites
newgenes <- pangenome$newgenes
k_init_new <- mean(newgenes)
new_heaps_model <- nls(newgenes ~ k * newgenomes^(-alpha), start = list(k = k_init_new, alpha = 0))
print(summary(new_heaps_model))

dev.off()
