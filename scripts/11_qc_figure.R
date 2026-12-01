# Figure S2: data quality checks on the inputs to the analysis.
#   a  chromosome size of every downloaded genome, with the 4 to 8 Mb filter used in step 3
#   b  genomes left after each step, per set
#   c  alignment coverage of every pair, with the 80% threshold used in step 6
.args <- commandArgs(trailingOnly = FALSE)
source(file.path(dirname(normalizePath(sub("--file=", "", .args[grep("--file=", .args)]))), "theme_pub.R"))

set_cols <- c(mixed = CORAL, alloputida = TEAL)
set_labs <- expression("Mixed NCBI set", italic("P. alloputida"))

cand <- read_tsv(file.path(lists, "candidates.tsv"), show_col_types = FALSE, col_types = cols(.default = "c"))
log  <- read_tsv(file.path(lists, "dedup_log.tsv"), show_col_types = FALSE,
                 col_types = cols(.default = "c")) |>
  mutate(chromosome_bp = as.numeric(chromosome_bp), kept = as.logical(kept))
pools <- bind_rows(lapply(c("mixed", "alloputida"), function(s)
  read_tsv(file.path(lists, paste0("pool_", s, ".tsv")), show_col_types = FALSE,
           col_types = cols(.default = "c"))))
lvl <- c("mixed", "alloputida")

# a: chromosome sizes
sizes <- log |> filter(status == "ok") |> mutate(set = factor(set, lvl))
pa <- ggplot(sizes, aes(chromosome_bp / 1e6, set, colour = set)) +
  geom_vline(xintercept = c(4, 8), linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_jitter(height = 0.18, width = 0, size = 1.4, alpha = 0.7) +
  scale_colour_manual(values = set_cols, guide = "none") +
  scale_y_discrete(labels = set_labs) +
  scale_x_continuous(limits = c(3, 9), breaks = 3:9) +
  labs(x = "Chromosome size (Mb)", y = NULL, tag = "a")

# b: genomes left after each step
stage_lvl <- c("Listed", "Downloaded", "4 to 8 Mb", "Unique (Mash)", "Pool")
steps <- bind_rows(
  cand |> count(set) |> mutate(stage = "Listed"),
  log |> filter(status == "ok") |> count(set) |> mutate(stage = "Downloaded"),
  log |> filter(status == "ok", reason != "chromosome_size_outside_4-8Mb") |> count(set) |>
    mutate(stage = "4 to 8 Mb"),
  log |> filter(kept) |> count(set) |> mutate(stage = "Unique (Mash)"),
  pools |> count(set) |> mutate(stage = "Pool")
) |> mutate(stage = factor(stage, stage_lvl), set = factor(set, lvl))
pb <- ggplot(steps, aes(stage, n, fill = set)) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = INK, linewidth = 0.3) +
  geom_text(aes(label = n), position = position_dodge(0.75), vjust = -0.4, size = 2.7) +
  scale_fill_manual(values = set_cols, labels = set_labs) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Genomes", tag = "b") +
  theme(legend.position = "top", axis.text.x = element_text(size = 8))

# c: alignment coverage of every pair
pairs <- bind_rows(
  read_tsv(file.path(res, "pairs_mixed.tsv"), show_col_types = FALSE),
  read_tsv(file.path(res, "pairs_alloputida.tsv"), show_col_types = FALSE)
) |>
  mutate(pairing = ifelse(as.logical(same_species), "Same GTDB species", "Different GTDB species"),
         pool = factor(pool, lvl, labels = c("bold('Mixed NCBI set')", "bolditalic('P. alloputida')")))
pc <- ggplot(pairs, aes(cov, fill = pairing)) +
  geom_histogram(binwidth = 0.025, boundary = 0, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.8, linetype = "dashed", linewidth = 0.5) +
  annotate("text", x = 0.79, y = Inf, label = "80% threshold", hjust = 1, vjust = 1.5, size = 2.8) +
  facet_wrap(~pool, ncol = 2, scales = "free_y", labeller = label_parsed) +
  scale_fill_manual(values = c("Same GTDB species" = TEAL, "Different GTDB species" = CORAL)) +
  scale_x_continuous(labels = scales::percent) + coord_cartesian(xlim = c(0, 1.025)) +
  labs(x = "Share of the two genomes aligned (coverage)", y = "Genome pairs", tag = "c") +
  theme(legend.position = "bottom")

save_grid(list(pa, pb, pc), list(c(1, 1, 1), c(1, 2, 2), c(2, 1, 2)),
          nrow = 2, ncol = 2, name = "figS2_data_quality", w = 9, h = 6.5, heights = c(1, 1.15))
cat("Figure S2 written to", figs, "\n")
