library(here)
library(ggplot2)
library(svglite)

svglite("FigS5.svg", width = 12, height = 8.5)
custom_colors <- c("Eleusine"="#f9756d",        "Eragrostis"="#d69100", "Cenchrus"="#6fb000",   "Setaria"="#00b813",
                   "Stenotaphrum"="#00bd60",    "Urochloa"="#00c08e",    "Panicum"="#00c0b4",    "Triticum"="#00a8ff",
                   "Lolium"="#bc81ff",          "Oryza"="#ff61bf",      "Leersia"="#ff6a9a")
desired_legend_order <- c("Eleusine","Eragrostis","Cenchrus","Setaria","Stenotaphrum","Urochloa","Panicum","Triticum","Oryza","Leersia")


gene_data <- read.table(here("data", "orthologues_pav.tsv"), header = TRUE, row.names = 1, sep="\t")
gene_data <- gene_data[-1,]
size_data = dim(gene_data)
for (i in 1:size_data[2]){
  temp = as.numeric(gene_data[,i]); 
  temp[is.na(temp)] <- 0
  gene_data[,i] <- temp;
}

gene_sums <- rowSums(gene_data)
gene_data <- gene_data[gene_sums >= 2 & gene_sums < 266, ]

host_data <- read.table(here("data", "host.txt"), header = FALSE, sep="\t", col.names = c("Isolate", "Host"), fill = TRUE, stringsAsFactors = FALSE)
host_data$Isolate <- trimws(host_data$Isolate)
host_data$Host <- trimws(host_data$Host)
sample_names <- trimws(colnames(gene_data))
matched_idx <- match(sample_names, host_data$Isolate)
host <- host_data$Host[matched_idx]
if (any(is.na(host))) {
  missing_samples <- sample_names[is.na(host)]
  print("Absent in host.txt:")
  print(missing_samples)
}


## MDS
dist_matrix <- dist(t(gene_data), method = "binary")
mds_result <- cmdscale(dist_matrix, k = 3, eig = TRUE)
mds_eig <- mds_result$eig
mds_var <- round((mds_eig / sum(mds_eig)) * 100, 2)
mds_data <- data.frame(Dim1 = mds_result$points[,1],
                       Dim2 = mds_result$points[,2],
                       Dim3 = mds_result$points[,3],
                       Host = host)
mds_plot <- ggplot(mds_data, aes(x=Dim1, y=Dim3, color=Host)) +
  geom_point(size = 4, stroke = 2) +
  scale_color_manual(values = custom_colors, breaks = desired_legend_order) +
  xlab(paste0("Dimension 1 (", mds_var[1], "%)")) +
  ylab(paste0("Dimension 3 (", mds_var[3], "%)")) +
  theme(
    axis.title.x      = element_text(size = 20, face = "bold", color = "black"),
    axis.title.y      = element_text(size = 20, face = "bold", color = "black"),
    axis.text.x       = element_text(size = 20, face = "bold", color = "black"),
    axis.text.y       = element_text(size = 20, face = "bold", color = "black"),
    axis.ticks        = element_line(linewidth = 2, color = "black"),
    axis.ticks.length = unit(3, "mm"),
    panel.background  = element_rect(fill = "white", color = "black"),
    plot.background   = element_rect(fill = "white"),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 2),
    panel.grid        = element_blank(),
    plot.title        = element_text(hjust = 0.5, size = 20, face = "bold"),
    legend.text       = element_text(size = 20, face = "italic", color = "black"),
    legend.title      = element_text(size = 20, face = "bold", color = "black"),
    legend.key        = element_rect(color = NA, fill = "white"),
    legend.key.size   = unit(1.2, "cm")
  )

print(mds_plot)
dev.off()
