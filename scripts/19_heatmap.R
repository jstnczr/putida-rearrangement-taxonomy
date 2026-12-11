#!/usr/bin/env Rscript
# 19_heatmap.R   (step 7)
#
# The figure: an all-against-all matrix of percent aligned, rows and columns
# ordered by the Mash distance dendrogram, with annotation strips for GTDB
# species and for which genomes carry the NCBI "Pseudomonas putida" name.
#
# Cells below the coverage cutoff are drawn in grey, not as a colour on the
# scale. That matters. Those pairs are not "highly rearranged", they are pairs
# where too little of the genome aligned to judge gene order at all, which is
# the point Fig. 4c makes. Colouring them would contradict it.
#
# Panel A  percent aligned (cov_mean), low-coverage cells masked
# Panel B  largest inverted block, in Mb, same ordering, same mask
# Side bar per genome: how many other genomes it is collinear with
#
# Install once:
#   if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
#   BiocManager::install("ComplexHeatmap")
#   install.packages(c("circlize", "ape", "optparse"))
#
# Usage:
#   Rscript 19_heatmap.R --manifest results/extension/genome_manifest.csv
#   Rscript 19_heatmap.R --manifest ... --tree gtdbtk_tree/gtdbtk.unrooted.tree

suppressPackageStartupMessages({
  library(optparse); library(ComplexHeatmap); library(circlize); library(grid)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--manifest", type = "character"),
  make_option("--pairs", type = "character", default = NULL),
  make_option("--distances", type = "character", default = NULL),
  make_option("--tree", type = "character", default = NULL,
              help = "optional Newick; a real phylogeny if you built one"),
  make_option("--min-cov", type = "double", default = 80,
              dest = "min_cov"),
  make_option("--min-inv", type = "double", default = 50000,
              dest = "min_inv"),
  make_option("--outdir", type = "character", default = NULL,
              help = "where the data outputs go; default beside the manifest"),
  make_option("--figdir", type = "character", default = "figures",
              help = "where the figure files go, matching the rest of the repo"),
  make_option("--label-cutoff", type = "integer", default = 60,
              dest = "label_cutoff",
              help = "hide genome names above this many genomes")
)))
if (is.null(opt$manifest)) stop("--manifest is required")

dir_of  <- dirname(opt$manifest)
pairs_f <- if (is.null(opt$pairs)) file.path(dir_of, "pair_metrics.tsv") else opt$pairs
dist_f  <- if (is.null(opt$distances)) file.path(dir_of, "mash_distance_matrix.tsv") else opt$distances
outdir  <- if (is.null(opt$outdir)) dir_of else opt$outdir
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
figdir  <- opt$figdir
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

man <- read.csv(opt$manifest, stringsAsFactors = FALSE)
if ("kept_after_dedup" %in% names(man))
  man <- man[tolower(as.character(man$kept_after_dedup)) %in% c("true","1","yes"), ]
pr <- read.delim(pairs_f, stringsAsFactors = FALSE)
n_raw <- nrow(pr)
# pair_metrics.tsv accumulates across runs and is never rewritten, so it can
# hold pairs for genomes that a later manifest no longer contains. Keep only
# pairs where both genomes are in the current set.
keep_pr <- pr$ref %in% man$ncbi_accession & pr$qry %in% man$ncbi_accession
pr <- pr[keep_pr, ]
cat(sprintf("[in] %d genomes, %d pairs (%d superseded pairs ignored)\n",
            nrow(man), nrow(pr), n_raw - nrow(pr)))

accs <- sort(unique(c(pr$ref, pr$qry)))
accs <- accs[accs %in% man$ncbi_accession]
n <- length(accs)
if (n < 3) stop("Fewer than three genomes with pair data.")

# ---- square matrices from the long pair table -----------------------------
fill_sym <- function(value_col, diag_value) {
  M <- matrix(NA_real_, n, n, dimnames = list(accs, accs))
  i <- match(pr$ref, accs); j <- match(pr$qry, accs)
  ok <- !is.na(i) & !is.na(j)
  M[cbind(i[ok], j[ok])] <- pr[[value_col]][ok]
  M[cbind(j[ok], i[ok])] <- pr[[value_col]][ok]
  diag(M) <- diag_value
  M
}
COV <- fill_sym("cov_mean", 100)
INV <- fill_sym("max_inv_bp", 0) / 1e6          # Mb

# ---- ordering --------------------------------------------------------------
if (!is.null(opt$tree)) {
  suppressPackageStartupMessages(library(ape))
  ph <- read.tree(opt$tree)
  ph <- keep.tip(ph, intersect(ph$tip.label, accs))
  ph <- multi2di(ph)
  dend <- as.dendrogram(as.hclust(chronos(ph, quiet = TRUE)))
  tree_kind <- "bac120 phylogeny"
  accs_ord <- labels(dend)
} else {
  if (!file.exists(dist_f))
    stop("No distance matrix. Run 18_build_tree.py, or pass --distances.")
  D <- as.matrix(read.delim(dist_f, row.names = 1, check.names = FALSE))
  D <- D[accs, accs]
  dend <- as.dendrogram(hclust(as.dist(D), method = "average"))
  tree_kind <- "Mash distance dendrogram (not a phylogeny)"
  accs_ord <- labels(dend)
}
cat(sprintf("[order] %s\n", tree_kind))

# ---- mask: low-coverage pairs are not comparable ---------------------------
mask <- COV < opt$min_cov
COVm <- COV; COVm[mask] <- NA
INVm <- INV; INVm[mask] <- NA
cat(sprintf("[mask] %.1f%% of off-diagonal cells are below %.0f%% aligned\n",
            100 * sum(mask[upper.tri(mask)]) / sum(upper.tri(mask)), opt$min_cov))

# ---- annotations -----------------------------------------------------------
m <- man[match(accs, man$ncbi_accession), ]
sp <- m$gtdb_species
sp_lev <- names(sort(table(sp), decreasing = TRUE))
# Name the big clusters; everything rare becomes one category so the legend
# stays readable.
if (length(sp_lev) > 8) {
  keep_lev <- sp_lev[1:7]
  sp <- ifelse(sp %in% keep_lev, sp, "other species")
  sp_lev <- c(keep_lev, "other species")
}
# Abbreviate the genus for display only. The full name is 15 characters of
# every legend entry and pushes the labels off the canvas.
abbrev <- function(x) sub("^Aquipseudomonas ", "A. ", x)
sp <- abbrev(sp); sp_lev <- abbrev(sp_lev)
pal <- structure(
  c("#3B6FB6", "#D1762F", "#4F9D69", "#B5485D", "#7B61A8",
    "#8A6F4E", "#C2A83E", "#5B8DA8", "#9E9E9E")[seq_along(sp_lev)],
  names = sp_lev)

collinear_n <- sapply(accs, function(a) {
  s <- pr[(pr$ref == a | pr$qry == a) & pr$call_mean == "collinear", ]
  nrow(s)
})

ann <- HeatmapAnnotation(
  `GTDB species` = factor(sp, levels = sp_lev),
  `NCBI "P. putida"` = ifelse(m$in_ncbi_label, "yes", "no"),
  `KT2440` = ifelse(m$is_kt2440 %in% c(TRUE, "True", "true"), "yes", "no"),
  `collinear partners` = anno_barplot(collinear_n, bar_width = 0.9,
                                      gp = gpar(fill = "grey35", col = NA),
                                      height = unit(12, "mm")),
  col = list(`GTDB species` = pal,
             `NCBI "P. putida"` = c(yes = "#222222", no = "#E8E8E8"),
             `KT2440` = c(yes = "#D1262F", no = "#F2F2F2")),
  annotation_name_gp = gpar(fontsize = 8),
  simple_anno_size = unit(4, "mm"),
  gap = unit(0.6, "mm"))

show_names <- n <= opt$label_cutoff

mk <- function(M, title, col_fun, legend_title) {
  Heatmap(M, name = legend_title, col = col_fun,
          na_col = "grey88",
          cluster_rows = dend, cluster_columns = dend,
          show_row_names = show_names, show_column_names = show_names,
          row_names_gp = gpar(fontsize = 5), column_names_gp = gpar(fontsize = 5),
          row_dend_width = unit(18, "mm"), column_dend_height = unit(14, "mm"),
          top_annotation = ann,
          column_title = title, column_title_gp = gpar(fontsize = 10),
          heatmap_legend_param = list(title_gp = gpar(fontsize = 8),
                                      labels_gp = gpar(fontsize = 7)))
}

# Panel A shows the full 0-100% range: it IS percent aligned, so nothing
# needs hiding, and a pair at 78% is not the same as one at 12%. The colour
# steps noticeably at the comparability threshold so the reader can still see
# where gene order becomes judgeable.
# Nothing interesting happens below ~60% aligned: those are simply different
# species. The ramp therefore stays flat and pale there and spends most of its
# range between the comparability threshold and 100%, where the within-species
# structure actually varies.
col_cov <- colorRamp2(c(0, 50, 65, opt$min_cov, 88, 94, 100),
                      c("#FDFBF7", "#F6EFE1", "#E4EADB", "#A8CDBE",
                        "#5BA891", "#2A7A6B", "#0E3B4A"))
inv_max <- max(INVm, na.rm = TRUE)
col_inv <- colorRamp2(c(0, max(inv_max, 0.05) / 2, max(inv_max, 0.1)),
                      c("#F7F4E9", "#E0A458", "#8C2F39"))

h1 <- mk(COV, sprintf("A  Percent aligned (gene order judgeable above %.0f%%)",
                      opt$min_cov), col_cov, "% aligned")
h2 <- mk(INVm, "B  Largest inverted block (Mb), comparable pairs only",
         col_inv, "Mb")

side <- sprintf("Ordering: %s. n = %d genomes, %d pairs.", tree_kind, n, nrow(pr))

for (dev in c("pdf", "png")) {
  f <- file.path(figdir, paste0("fig_heatmap_three_groups.", dev))
  w <- 11.5; h <- 8.5
  if (dev == "pdf") pdf(f, width = w, height = h)
  else png(f, width = w, height = h, units = "in", res = 300)
  draw(h1, heatmap_legend_side = "right", annotation_legend_side = "right",
       padding = unit(c(2, 2, 2, 8), "mm"),
       column_title = "Pairwise genome comparison across three species groups",
       column_title_gp = gpar(fontsize = 12, fontface = "bold"))
  grid.text(side, x = 0.01, y = 0.012, just = "left", gp = gpar(fontsize = 7))
  if (dev == "pdf") {
    draw(h2, heatmap_legend_side = "right", annotation_legend_side = "right",
         padding = unit(c(2, 2, 2, 8), "mm"))
    grid.text(side, x = 0.01, y = 0.012, just = "left", gp = gpar(fontsize = 7))
  }
  dev.off()
  cat(sprintf("[wrote] %s\n", f))
}

f <- file.path(figdir, "fig_heatmap_panelB.png")
png(f, width = 11.5, height = 8.5, units = "in", res = 300)
draw(h2, heatmap_legend_side = "right", annotation_legend_side = "right",
     padding = unit(c(2, 2, 2, 8), "mm"))
grid.text(side, x = 0.01, y = 0.012, just = "left", gp = gpar(fontsize = 7))
dev.off()
cat(sprintf("[wrote] %s\n", f))

# ---- the numbers the caption needs ----------------------------------------
cat("\n==== for the caption and the results text ====\n")
pr$rel <- ifelse(
  man$gtdb_species[match(pr$ref, man$ncbi_accession)] ==
  man$gtdb_species[match(pr$qry, man$ncbi_accession)],
  "within species", "between species")
tb <- table(pr$rel, pr$call_mean)
print(tb)
cat("\ncall rule using cov_ref instead of cov_mean:\n")
print(table(pr$rel, pr$call_ref))
cat(sprintf("\ncomparable pairs (>= %.0f%% aligned) that are inverted:\n", opt$min_cov))
cmp <- pr[pr$cov_mean >= opt$min_cov, ]
for (r in sort(unique(cmp$rel[!is.na(cmp$rel)]))) {
  s <- cmp[!is.na(cmp$rel) & cmp$rel == r, ]
  cat(sprintf("  %-16s %d / %d = %.0f%%\n", r,
              sum(s$max_inv_bp >= opt$min_inv), nrow(s),
              100 * mean(s$max_inv_bp >= opt$min_inv)))
}
cat("\nlow-coverage share, the headline comparison:\n")
for (r in rownames(tb)) {
  n_tot <- sum(tb[r, ]); n_lc <- tb[r, "low_coverage"]
  cat(sprintf("  %-16s %d / %d = %.1f%% low coverage\n", r, n_lc, n_tot,
              100 * n_lc / n_tot))
}
cat("\nIf the two call rules disagree, report both. That disagreement is your\n")
cat("point about the survey\'s method, not a problem with this analysis.\n")
