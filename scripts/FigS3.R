library(here)
library(ggtree)
library(ape)
library(ggplot2)
library(patchwork)
library(svglite)


host <- read.csv(here("data", "host.txt"), sep="\t", header=FALSE)
colnames(host) <- c("isolate","host")

tip_info <- data.frame(
  isolate = host$isolate,
  group = host$host
)

host_color <- c(
  "Eleusine"     = "#f9756d",
  "Eragrostis"   = "#ea842c",
  "Cenchrus"     = "#9ca800",
  "Setaria"      = "#6fb000",
  "Stenotaphrum" = "#00b813",
  "Urochloa"     = "#00bd60",
  "Panicum"      = "#00c08e",
  "Triticum"     = "#00b5ef",
  "Lolium"       = "#bc81ff",
  "Oryza"        = "#ff61bf",
  "Leersia"      = "#ff6a9a"
)

draw_tree <- function(treefile, title){
  tree <- read.tree(here("data",treefile))
  ggtree(tree, layout="daylight", linewidth = 2) %<+% tip_info +
    geom_tippoint(aes(color=group), size = 3) +
    scale_color_manual(values = host_color) +
    ggtitle(title) +
    theme(
      plot.title = element_text(
        size = 20,
        face = "bold",
        hjust = 0.5,
        color = "black"
      )
    )
}

p1 <- draw_tree(
  "mo_graph_snv.treefile",
  "Graph-based SNVs"
)

p2 <- draw_tree(
  "mo_assembly_ffd.treefile",
  "Assembly-based FFDs"
)

p3 <- draw_tree(
  "mo_assembly_snv.treefile",
  "Assembly-based SNVs"
)

p4 <- draw_tree(
  "mo_sco.treefile",
  "Single-copy Orthologues"
)


## Final Plot
svglite("FigS3.svg", width = 17, height = 17)

(p1 + p2 + p3 + p4) +
  plot_layout(
    ncol = 2,
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(
        size = 24,
        face = "bold",
        color = "black"
      )
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(
      size = 20,
      face = "italic",
      color = "black"
    ),
    legend.key.size = unit(1.2, "cm"),
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )

dev.off()
