library(here)
library(circlize)
library(grid)
library(svglite)

svglite("Fig1.svg")

df <- read.csv(here("data", "vars_per_windows.csv"), header = TRUE)
df$chr <- factor(df$chr, levels = paste0("chr", 1:7))
df$bin <- as.numeric(df$bin)

data_cols <- c("gene_bp.10kb", "INS.10kb", "DEL.10kb", "SNP.10kb", "MNP.10kb", "SV.10kb")
track_labels <- c("gene_bp", "INS", "DEL", "SNP", "MNP", "SV")
colors <- c("black", "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00")

n_chr <- length(levels(df$chr))
gap <- rep(2, n_chr)
gap[7] <- 10

circos.clear()
circos.par(
  gap.degree = gap,
  track.margin = c(0.001, 0.001),
  start.degree = 85,
  clock.wise = TRUE,
  circle.margin = c(0.02,0.02,0.02,0.02)
)
circos.initialize(factors = df$chr, x = df$bin)

bin_width <- 100000
circos.track(
  ylim = c(0, 1),
  track.height = 0.05,
  bg.border = NA,
  panel.fun = function(x, y) {
    chr = CELL_META$sector.index
    xlim = CELL_META$xlim
    chr_len = xlim[2]
    ticks <- seq(0, chr_len, by = 100000)
    is_mb <- ticks %% 1000000 == 0
    for (i in seq_along(ticks)) {
      circos.lines(
        x = rep(ticks[i], 2),
	y = if (is_mb[i]) c(0.5, 1) else c(0.5, 0.7),
        sector.index = chr,
        col = if (is_mb[i]) "black" else "gray30",
	lwd = 1.2
      )
      if (is_mb[i]) {
        circos.text(
          x = ticks[i], y = 2,
          labels = paste0(ticks[i]/1e6),
          sector.index = chr,
          cex = 0.8, adj = c(0.5, 0.5),
          niceFacing = TRUE, font = 2
        )
      }
    }
  }
)

for (chr in levels(df$chr)) {
  mid <- mean(range(df[df$chr == chr, "bin"]))
  circos.text(
    x = mid, y = 3.9, labels = chr,
    sector.index = chr, facing = "bending.outside",
    cex = 1, niceFacing = TRUE, font = 2
  )
}

for (i in 1:length(data_cols)) {
  maxy <- max(df[[data_cols[i]]], na.rm = TRUE)
  circos.track(
    factors = df$chr,
    x = df$bin,
    y = df[[data_cols[i]]],
    ylim = c(0, maxy),
    track.height = 0.1,
    bg.border = NA,
    panel.fun = function(x, y) {
      xlim <- CELL_META$xlim
      circos.rect(xlim[1], 0, xlim[2], maxy, col = "#EEEEEE", border = NA)
      for (j in seq_along(x)) {
        circos.rect(
          xleft = x[j] - 50000, xright = x[j] + 50000,
          ybottom = 0, ytop = y[j],
          col = colors[i], border = colors[i]
        )
      }
    }
  )
}

circos.clear()

label_list <- c("","a","b","c","d","e","f")
for(i in seq_along(label_list)) {
  grid.text(label_list[i], x=0.5, y=0.924-(i-1)*0.043,gp=gpar(fontsize=10,fontface="bold"))
}

dev.off()
