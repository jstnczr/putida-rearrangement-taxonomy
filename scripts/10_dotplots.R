# Figure 7: dot plots drawn from the MUMmer alignments themselves (step 5 output in $WORK/coords).
# Each line is one alignment: genome 1 position on x, genome 2 position on y.
# Three example pairs are picked by fixed rules, not by eye:
#   a  P. alloputida pair called collinear with the highest coverage
#   b  P. alloputida pair called inverted (coverage at least 0.9) with the largest inversion
#   c  mixed-set pair between species called low coverage, with coverage closest to the median of such pairs
# Same orientation rule as step 6: the strand holding most aligned sequence is forward.
.args <- commandArgs(trailingOnly = FALSE)
source(file.path(dirname(normalizePath(sub("--file=", "", .args[grep("--file=", .args)]))), "theme_pub.R"))

pairs <- bind_rows(
  read_tsv(file.path(res, "pairs_alloputida.tsv"), show_col_types = FALSE),
  read_tsv(file.path(res, "pairs_mixed.tsv"), show_col_types = FALSE)
) |> mutate(between = !as.logical(same_species))

allo <- filter(pairs, pool == "alloputida")
pick_a <- allo |> filter(verdict == "collinear") |> slice_max(cov, n = 1, with_ties = FALSE)
pick_b <- allo |> filter(verdict == "inverted", cov >= 0.9) |>
  slice_max(longest_inv, n = 1, with_ties = FALSE)
betw <- filter(pairs, pool == "mixed", between)
low <- filter(betw, verdict == "low_coverage")
pick_c <- if (nrow(low) > 0) {
  low |> slice_min(abs(cov - median(cov)), n = 1, with_ties = FALSE)
} else {
  betw |> slice_min(cov, n = 1, with_ties = FALSE)   # no low-coverage pairs (test data only)
}

read_coords <- function(r) {
  f <- file.path(work, "coords", r$pool, paste0(r$A, "__", r$B, ".coords"))
  if (!file.exists(f) || grepl("^#no_alignments", readLines(f, n = 1))) return(NULL)
  co <- read_tsv(f, col_names = c("rs", "re", "qs", "qe", "len1", "len2", "idy", "rlen", "qlen",
                                  "covr", "covq", "tagr", "tagq"),
                 show_col_types = FALSE, comment = "#")
  co <- co |> mutate(meanlen = ceiling((abs(re - rs + 1) + abs(qe - qs + 1)) / 2),
                     strand = ifelse(qe - qs > 0, "+", "-"))
  if (sum(co$meanlen[co$strand == "-"]) > sum(co$meanlen[co$strand == "+"])) {
    co <- co |> mutate(qs = qlen - qs + 1, qe = qlen - qe + 1,
                       strand = ifelse(qe - qs > 0, "+", "-"))
  }
  co
}

panels <- list(
  list(r = pick_a, title = "a   Collinear: same genoform"),
  list(r = pick_b, title = "b   Inversion over 50 kb"),
  list(r = pick_c, title = "c   Different species")
)
segs <- bind_rows(lapply(panels, function(p) {
  if (nrow(p$r) == 0) return(NULL)
  co <- read_coords(p$r); if (is.null(co)) return(NULL)
  mutate(co, panel = p$title, cov = p$r$cov)
}))
segs$panel <- factor(segs$panel, sapply(panels, `[[`, "title"))
covs <- segs |> distinct(panel, cov) |>
  mutate(lab = sprintf("aligned: %.0f%%", 100 * cov))

p7 <- ggplot(segs) +
  geom_segment(aes(x = rs / 1e6, xend = re / 1e6, y = qs / 1e6, yend = qe / 1e6, colour = strand),
               linewidth = 0.8, lineend = "round") +
  geom_text(data = covs, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.6, size = 3) +
  facet_wrap(~panel, nrow = 1, scales = "free") +
  scale_colour_manual(values = c("+" = "grey25", "-" = PURPLE),
                      labels = c("+" = "Same orientation", "-" = "Reversed")) +
  labs(x = "Genome 1 position (Mb)", y = "Genome 2 position (Mb)") +
  theme(aspect.ratio = 1, legend.position = "bottom", panel.spacing = unit(0.6, "cm"))
save(p7, "fig7_dotplots", w = 8, h = 3.6)

# Record which pairs were drawn, and check the LOC explanation on all between-species pairs
inv_share <- if (nrow(low) > 0) mean(as.logical(low$inv10)) else NA
desc <- function(lbl, r) {
  if (nrow(r) == 0) return(paste0(lbl, ": no pair met the rule"))
  sprintf("%s: %s (%s) vs %s (%s), coverage %.3f, longest inverted block %s bp, verdict %s",
          lbl, r$A, r$species_A, r$B, r$species_B, r$cov, r$longest_inv, r$verdict)
}
note <- c(desc("a", pick_a), desc("b", pick_b), desc("c", pick_c), "",
          sprintf(paste("Between-species low-coverage pairs showing an inverted block over 10 kb",
                        "(the reason LOC rarely fires): %s of %d"),
                  ifelse(is.na(inv_share), "NA", sprintf("%.0f%%", 100 * inv_share)), nrow(low)))
writeLines(note, file.path(res, "dotplot_pairs.txt"))
cat(note, sep = "\n"); cat("Figure 7 written to", figs, "\n")
