library(here)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(svglite)

sv	<- read.csv(here("data", "pav_frequency_sv.csv"),	row.names = 1,	check.names = FALSE)
nonsv	<- read.csv(here("data", "pav_frequency_nonsv.csv"),	row.names = 1,	check.names = FALSE)
sv <- sv[order(-rowMeans(sv)), ]
nonsv <- nonsv[order(-rowMeans(nonsv)), ]

col_fun <- colorRamp2(
    c(0, 0.5, 1),
    c("#FFF7F3",
      "#EF6548",
      "#67000D")
)

## SV
ht1 <- Heatmap(
    sv,
    name = "Frequency",
    col = col_fun,

    cluster_rows = TRUE,
    cluster_columns = FALSE,

    show_row_names = FALSE,
    show_column_names = TRUE,

    column_names_side = "top",
    column_names_gp = gpar(fontsize = 20, fontface = "bold.italic"),

    column_title = "SV+ genes",
    column_title_gp = gpar(fontsize = 20, fontface = "bold"),

    width = unit(120, "mm"),
    row_dend_width = unit(5.5, "mm"),

    show_heatmap_legend = FALSE,

    use_raster = TRUE,
    raster_quality = 3,

    border = FALSE,
    rect_gp = gpar(col = NA)
)

## Non-SV
ht2 <- Heatmap(
    nonsv,
    name = "Frequency",
    col = col_fun,

    cluster_rows = TRUE,
    cluster_columns = FALSE,

    show_row_names = FALSE,
    show_column_names = TRUE,

    column_names_side = "top",
    column_names_gp = gpar(fontsize = 20, fontface = "bold.italic"),

    column_title = "SV- genes",
    column_title_gp = gpar(fontsize = 20, fontface = "bold"),

    width = unit(120, "mm"),
    row_dend_width = unit(5.5, "mm"),
    
    show_heatmap_legend = FALSE,

    use_raster = TRUE,
    raster_quality = 3,

    border = FALSE,
    rect_gp = gpar(col = NA)
)


## Final Plot
svglite("FigS7.svg", width = 17, height = 17)
grid.newpage()
pushViewport(
    viewport(
        layout = grid.layout(
            nrow = 2,
            ncol = 2,
            heights = unit.c(unit(0.93, "npc"),
                             unit(0.07, "npc"))
        )
    )
)

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
draw(ht1, newpage = FALSE, show_heatmap_legend = FALSE)
popViewport()

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
draw(ht2, newpage = FALSE, show_heatmap_legend = FALSE)
popViewport()

lgd <- Legend(
    title = "Frequency",
    col_fun = col_fun,
    at = c(0, 1),
    labels = c("0", "1"),
    direction = "horizontal",
    legend_width = unit(50, "mm"),
    title_gp = gpar(fontsize = 20, fontface = "bold"),
    labels_gp = gpar(fontsize = 20, fontface = "bold")
)

pushViewport(viewport(
    x = 0.5,
    y = 0.015,
    width = 1,
    height = 0.06,
    just = c("center", "bottom")
))

draw(lgd)
popViewport()
dev.off()
