library(here)
library(ape)
library(Cairo)
library(circlize)
library(ComplexHeatmap)
library(cowplot)
library(ggnewscale)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(svglite)
library(tidyverse)

svglite('Fig2.svg', width = 17, height = 14)

# Host data
host <- read.csv(here("data", "host.txt"), sep = "\t", header = FALSE)
colnames(host) <- c("Isolate", "Host")
tip_info <- data.frame(Isolate = host$Isolate, Host = host$Host)

# Meta data; Collection year & Continent
meta <- read.csv(here("data", "meta.txt"), sep = "\t", stringsAsFactors = FALSE)
meta$Year_bin <- cut(
  meta$Year,
  breaks = c(1900, 1980, 1990, 2000, 2010, 2020, 2030),
  labels = c("<1980", "1980s", "1990s", "2000s", "2010s", "2020s"),
  right = FALSE
)

# Color
host_color <- c("Eleusine"="#f9756d", "Eragrostis"="#d69100", "Cenchrus"="#6fb000",
                "Setaria"="#00b813", "Stenotaphrum"="#00bd60", "Urochloa"="#00c08e",
                "Panicum"="#00c0b4", "Triticum"="#00a8ff", "Lolium"="#bc81ff",
                "Oryza"="#ff61bf", "Leersia"="#ff6a9a")
continent_color <- c("Asia" = "#1b9e77", "Europe" = "#d95f02", "Africa" = "#7570b3",
                      "North America" = "#e7298a", "South America" = "#66a61e")
year_color <- c("<1980" = "#d0d1e6", "1980s" = "#a6bddb", "1990s" = "#74a9cf",
                  "2000s" = "#2b8cbe", "2010s" = "#045a8d", "2020s" = "#023858")

## Phylogenetic tree
tree <- read.tree(here("data","mo_graph_ffd.treefile"))
meta$Isolate <- factor(meta$Isolate, levels = tree$tip.label)

p1 <- ggtree(tree, layout = "circular") %<+% tip_info +
  geom_tree(size = 1) +
  geom_tippoint(aes(color = Host), size = 2) +
  scale_color_manual(values = host_color,
		     guide = guide_legend(
					  direction = "vertical",
					  ncol = 1,
					  label.theme = element_text(face = "bold.italic", size = 20))
		     ) +
  theme(legend.position = "right")

p1 <- p1 +
  geom_fruit(
    data = meta,
    geom = geom_tile,
    mapping = aes(y = Isolate, fill = Continent),
    width = 0.01,
    offset = 0.072
  ) +
  scale_fill_manual(values = continent_color,
		    na.value = "grey",
		    name = "Continent",
		    guide = guide_legend(
					 direction = "vertical",
					 ncol = 1)
		    ) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    data = meta,
    geom = geom_tile,
    mapping = aes(y = Isolate, fill = Year_bin),
    width = 0.01,
    offset = 0.075
  ) +
  scale_fill_manual(values = year_color,
		    na.value = "grey",
		    name = "Collection Year",
		    guide = guide_legend(
					 direction = "vertical",
					 ncol = 1)
		    ) +
  theme(legend.text = element_text(size=20, face="bold"),
	legend.title = element_text(size=20, face="bold"),
  	legend.position = "bottom",
	legend.box = "horizontal",
  )


## ANI matrix
ANI <- read.table(here("data", "ani_matrix.tsv"), header=FALSE, sep='\t')
ANI <- data.frame(lapply(ANI, function(x) gsub("%", "", x)))
ANI_matrix <- as.matrix(ANI)
mode(ANI_matrix) <- "numeric"
rownames(ANI_matrix) <- host$Isolate
colnames(ANI_matrix) <- host$Isolate

min_val <- min(ANI_matrix, na.rm = TRUE)
max_val <- max(ANI_matrix, na.rm = TRUE)

# ANI color
ani_col_fun <- colorRamp2(
  seq(min_val, max_val, length = 6), 
  c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08519C", "#08306B")
)

left_ann <- rowAnnotation(
  Host = host$Host, 
  col = list(Host = host_color),
  show_legend = FALSE,
  annotation_name = NULL,
  show_annotation_name = FALSE
)

top_ann <- HeatmapAnnotation(
  Host = host$Host, 
  col = list(Host = host_color),
  annotation_name_gp = gpar(fontsize=20, fontface="bold"),
  show_legend = FALSE,
  annotation_name_side = "left"
)

p2 <- Heatmap(ANI_matrix, 
        name = "ANI",
        width = unit(15, "cm"),
        height = unit(15, "cm"),
        left_annotation = left_ann,
        top_annotation = top_ann,
        cluster_rows = TRUE,
        cluster_columns = TRUE,
	row_dend_gp = gpar(
			   col="black",
			   lwd=1
	),
	column_dend_gp = gpar(
			      col="black",
			      lwd=1
	),
        show_row_names = FALSE,
        show_column_names = FALSE,
        col = ani_col_fun,
        use_raster = TRUE,
        raster_quality = 3,
	heatmap_legend_param = list(direction="horizontal",
				    title = "ANI (%)",
				    title_position="topcenter",
				    title_gp = gpar(fontsize=20,fontface="bold"),
				    labels_gp = gpar(fontsize=20,fontface="bold")
				    )
)
p2 <- grid.grabExpr(
    draw(
        p2,
        heatmap_legend_side = "bottom",
        annotation_legend_side = "bottom"
    )
)
p2 <- ggdraw() + draw_grob(p2)


## PCA
pca	 <- read_table(here("data", "mo_graph.eigenvec"), col_names=FALSE)
eigenval <- scan(here("data", "mo_graph.eigenval"))

pca <- pca[,-1]
names(pca)[1] <- "ind"
names(pca)[2:ncol(pca)] <- paste0("PC", 1:(ncol(pca)-1))

host_pca <- host$Host[match(pca$ind, host$Isolate)]
pca <- as_tibble(data.frame(pca, host_pca))
pve <- data.frame(PC=1:20, pve=100*eigenval/sum(eigenval))

p3 <- ggplot(pca, aes(PC1, PC3, col=host_pca)) +
  geom_point(size = 2, alpha=0.7) +
  scale_color_manual(values = host_color) +
  xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) +
  ylab(paste0("PC3 (", signif(pve$pve[3], 3), "%)")) +
  theme(
    panel.background = element_rect(fill = "white", color = "black"),
    plot.background = element_rect(fill = "white"),
    panel.border = element_rect(color = "black", fill = NA, linewidth=2),
    text = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 20, face = "bold"),
    axis.title = element_text(size = 20, face = "bold"),
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(r=17, l=2),
    legend.position = "none"
  )

## Final plot
right_panel <- plot_grid(
  p2,
  p3,
  ncol = 1,
  rel_heights = c(1.1, 0.9)
)

final_plot <- ggdraw() +
  draw_plot(
    p1,
    x = 0,
    y = 0,
    width = 10/17,
    height = 1
  ) +
  draw_plot(
    right_panel,
    x = 10/17,
    y = 0,
    width = 7/17,
    height = 1
  ) +
  draw_text(
    "a",
    x=0.02,
    y=0.98,
    size=30,
    fontface="bold"
  ) +
  draw_text(
    "b",
    x=10/17+0.02,
    y=0.98,
    size=30,
    fontface="bold"
  ) +
  draw_text(
    "c",
    x=10/17+0.02,
    y=0.47,
    size=30,
    fontface="bold"
  )

## Draw
final_plot
dev.off()
