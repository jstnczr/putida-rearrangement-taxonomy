# Shared look for every figure: journal style, one colour key, PNG + PDF output.
# Sourced by 08_figures.R, 09_genoform_figure.R, 10_dotplots.R and 11_qc_figure.R.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(tidyr); library(grid)
})

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- Sys.getenv("REPO", unset = dirname(here))
work <- Sys.getenv("WORK", unset = file.path(Sys.getenv("HOME"), "work"))
res  <- file.path(repo, "results")
figs <- file.path(repo, "figures")
lists <- file.path(repo, "data", "lists")
dir.create(figs, showWarnings = FALSE)

# Colour key, used the same way on every figure and on the poster
TEAL   <- "#1D9E75"   # P. alloputida / GTDB species
CORAL  <- "#D85A30"   # other species / NCBI label / under 80% aligned
PURPLE <- "#7B61C9"   # inversion
GREY   <- "#C8C8C8"   # collinear / neutral
INK    <- "black"

theme_pub <- function(base = 10) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(
      axis.line   = element_line(colour = INK, linewidth = 0.5),
      axis.ticks  = element_line(colour = INK, linewidth = 0.5),
      axis.text   = element_text(colour = INK),
      axis.title  = element_text(colour = INK),
      legend.title = element_blank(),
      legend.key.size = unit(0.4, "cm"),
      strip.background = element_blank(),
      strip.text  = element_text(face = "bold", hjust = 0, size = base),
      plot.tag    = element_text(face = "bold", size = base + 2),
      plot.margin = margin(6, 10, 6, 6)
    )
}
theme_set(theme_pub())

save <- function(p, name, w = 6, h = 4) {
  ggsave(file.path(figs, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(figs, paste0(name, ".pdf")), p, width = w, height = h)
}

# Several ggplots on one page without extra packages.
# cells: list of c(row, first col, last col), one per plot.
save_grid <- function(plots, cells, nrow, ncol, name, w, h, heights = rep(1, nrow)) {
  draw <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(nrow, ncol, heights = unit(heights, "null"))))
    for (i in seq_along(plots)) {
      cl <- cells[[i]]
      print(plots[[i]], vp = viewport(layout.pos.row = cl[1], layout.pos.col = cl[2]:cl[3]))
    }
  }
  png(file.path(figs, paste0(name, ".png")), width = w, height = h, units = "in", res = 300)
  draw(); invisible(dev.off())
  pdf(file.path(figs, paste0(name, ".pdf")), width = w, height = h)
  draw(); invisible(dev.off())
}

pool_label <- function(x) recode(x, mixed = "Mixed NCBI set", alloputida = "P. alloputida")
