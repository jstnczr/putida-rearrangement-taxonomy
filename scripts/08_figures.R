# Step 8: figures 3, 4, 6 and S1, made only from the tables in data/lists/ and results/.
# Figure numbers follow the poster order; figures 1 and 2 are BioRender schematics.
.args <- commandArgs(trailingOnly = FALSE)
source(file.path(dirname(normalizePath(sub("--file=", "", .args[grep("--file=", .args)]))), "theme_pub.R"))

# Survey benchmarks, calculated from D'Iorio & Dewar (2022) data repository,
# curated_data/results_summary.csv (genoforms / synced genomes, 247 species with a count)
bench <- tibble(
  value = c(0.17, 0.30, 0.55, 0.62),
  label = c("'survey median (0.17)'", "'75th percentile (0.30)'", "'90th percentile (0.55)'",
            "italic('P. putida')*' in survey (0.62)'")
)
set_labels <- c(mixed = expression("Mixed NCBI set"), alloputida = expression(italic("P. alloputida")))

# Figure 3b: what NCBI calls the genomes GTDB assigns to P. alloputida
gtdb <- read_csv(file.path(lists, "alloputida_gtdb.csv"), show_col_types = FALSE) |>
  filter(`Assembly Level` == "Complete Genome") |>
  mutate(ncbi = sub(".*s__", "", `NCBI Taxonomy`),
         ncbi = ifelse(ncbi == "" | is.na(ncbi), "No species given", ncbi),
         kind = case_when(ncbi == "Pseudomonas alloputida" ~ "Correct label",
                          ncbi == "No species given" ~ "No label",
                          TRUE ~ "Other species label")) |>
  count(ncbi, kind) |> mutate(ncbi = reorder(ncbi, n))
p1 <- ggplot(gtdb, aes(n, ncbi, fill = kind)) +
  geom_col(colour = INK, linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = n), hjust = -0.4, size = 3.3) +
  scale_fill_manual(values = c("Correct label" = TEAL, "Other species label" = CORAL,
                               "No label" = GREY)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Complete genomes", y = "NCBI species label", tag = "b") +
  scale_y_discrete(labels = function(x) parse(text = ifelse(x == "No species given",
                   "'No species given'", paste0("italic('", x, "')")))) +
  theme(legend.position = c(0.75, 0.25))

# Figure 4: main result, genoforms per genome in 100 random subsets of 20
sc <- read_csv(file.path(res, "subsample_scores.csv"), show_col_types = FALSE) |>
  mutate(pool = factor(pool, c("mixed", "alloputida")))
p2 <- ggplot(sc, aes(pool, score, fill = pool)) +
  geom_hline(data = bench, aes(yintercept = value), linetype = "dashed",
             colour = "grey55", linewidth = 0.4) +
  geom_text(data = bench, aes(x = Inf, y = value, label = label), parse = TRUE,
            inherit.aes = FALSE, hjust = -0.05, size = 2.7, colour = "grey30") +
  geom_violin(alpha = 0.35, colour = NA, width = 0.8) +
  geom_boxplot(width = 0.14, outlier.shape = NA, colour = INK, fill = "white", linewidth = 0.4) +
  geom_jitter(aes(colour = pool), width = 0.06, height = 0, size = 0.9, alpha = 0.6) +
  scale_fill_manual(values = c(mixed = CORAL, alloputida = TEAL), guide = "none") +
  scale_colour_manual(values = c(mixed = CORAL, alloputida = TEAL), guide = "none") +
  scale_x_discrete(labels = set_labels) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Genoforms per genome") +
  theme(plot.margin = margin(6, 120, 6, 6))

# Figure 4b (poster Figure 5b): the same scores at every coverage cutoff (step 12)
sweep_file <- file.path(res, "cutoff_sweep.csv")
if (file.exists(sweep_file)) {
  sw <- read_csv(sweep_file, show_col_types = FALSE) |>
    group_by(pool, cutoff) |>
    summarise(med = median(score), lo = quantile(score, 0.025), hi = quantile(score, 0.975),
              .groups = "drop") |>
    mutate(pool = factor(pool, c("mixed", "alloputida")))
  p2b <- ggplot(sw, aes(cutoff, med, colour = pool, fill = pool)) +
    geom_vline(xintercept = 0.8, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    annotate("text", x = 0.8, y = 0.98, label = "survey cutoff", hjust = -0.08, size = 2.7,
             colour = "grey30") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
    scale_colour_manual(values = c(mixed = CORAL, alloputida = TEAL), labels = set_labels) +
    scale_fill_manual(values = c(mixed = CORAL, alloputida = TEAL), labels = set_labels) +
    scale_x_continuous(labels = scales::percent, breaks = seq(0.6, 0.95, 0.05)) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Alignment coverage needed to compare a pair", y = "Genoforms per genome", tag = "b") +
    theme(legend.position = "bottom", legend.text.align = 0)
  save_grid(list(p2 + labs(tag = "a"), p2b), list(c(1, 1, 1), c(1, 2, 2)), nrow = 1, ncol = 2,
            name = "fig4_scores", w = 11.5, h = 4)
} else {
  save(p2, "fig4_scores", w = 6, h = 4)
}

# Figure S1: does mixing in more species raise the score?
summ <- readLines(file.path(res, "summary.txt"))
rho <- sub(".*= ([-0-9.]+).*", "\\1", grep("Spearman rho", summ, value = TRUE))
p3 <- sc |> filter(pool == "mixed") |>
  ggplot(aes(n_species, score)) +
  geom_jitter(width = 0.12, height = 0, colour = CORAL, size = 1.6, alpha = 0.7) +
  scale_x_continuous(breaks = scales::breaks_pretty()) +
  labs(x = "GTDB species in subset of 20", y = "Genoforms per genome")
if (length(rho) == 1) {
  p3 <- p3 + annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5, size = 3.3,
                      label = paste0("Spearman rho = ", rho))
}
save(p3, "figS1_species_vs_score", w = 4.5, h = 3.5)

# Figure 6: outcome of every pairwise comparison
# (a) both genome sets  (b) mixed set, pairs within vs between species
po <- read_csv(file.path(res, "pair_outcomes.csv"), show_col_types = FALSE)
verdict_lab <- c(collinear = "Collinear", inverted = "Inversion over 50 kb",
                 low_coverage = "Under 80% aligned")
a <- po |> group_by(pool, verdict) |> summarise(n = sum(n), .groups = "drop") |>
  mutate(x = pool, panel = "a   All pairs")
b <- po |> filter(pool == "mixed") |>
  mutate(x = ifelse(between, "between", "within"), panel = "b   Mixed set only")
# (c) only the pairs that could be compared: is the inversion rate different?
cc <- po |> filter(verdict != "low_coverage") |> group_by(pool, verdict) |>
  summarise(n = sum(n), .groups = "drop") |> mutate(x = pool, panel = "c   Comparable pairs only")
four <- bind_rows(a, select(b, pool, verdict, n, x, panel), cc) |>
  group_by(panel, x) |> mutate(share = n / sum(n), total = sum(n)) |> ungroup() |>
  mutate(verdict = factor(verdict_lab[verdict], rev(verdict_lab)),
         x = factor(x, c("mixed", "alloputida", "within", "between")))
p4 <- ggplot(four, aes(x, share, fill = verdict)) +
  geom_col(width = 0.65, colour = INK, linewidth = 0.3) +
  geom_text(data = distinct(four, panel, x, total), aes(x, 1.05, label = paste0("n = ", total)),
            inherit.aes = FALSE, size = 3) +
  geom_text(data = filter(four, grepl("^c", panel), verdict == verdict_lab[["inverted"]]),
            aes(x, 1 - share / 2, label = scales::percent(share, accuracy = 1)),
            inherit.aes = FALSE, size = 3, colour = "white", fontface = "bold") +
  facet_grid(~panel, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Collinear" = GREY, "Inversion over 50 kb" = PURPLE,
                               "Under 80% aligned" = CORAL),
                    breaks = unname(verdict_lab)) +
  scale_x_discrete(breaks = c("mixed", "alloputida", "within", "between"),
                   labels = expression("Mixed NCBI set", italic("P. alloputida"),
                                       "Within species", "Between species")) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.09), breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Share of genome pairs") +
  theme(legend.position = "right", panel.spacing = unit(1.2, "cm"))
save(p4, "fig6_pair_outcomes", w = 9.5, h = 3.6)

# Figure 3a: how the two genome lists overlap. Counts come from the CSVs, not hardcoded.
circle_xy <- function(cx, cy, r, n = 240) {
  ang <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(ang), y = cy + r * sin(ang))
}
acc_key <- function(acc) sub("\\..*$", "", sub("^[^_]+_", "", acc))
read_set <- function(f) {
  read_csv(file.path(lists, f), show_col_types = FALSE) |>
    filter(`Assembly Level` == "Complete Genome") |>
    mutate(k = acc_key(Accession), gcf = grepl("^GCF_", Accession)) |>
    arrange(k, desc(gcf)) |>
    distinct(k, .keep_all = TRUE)
}
mix <- read_set("mixed_gtdb.csv")
allo <- read_set("alloputida_gtdb.csv")
n_both <- length(intersect(mix$k, allo$k))
n_sp <- n_distinct(sub(".*s__", "", mix$`GTDB Taxonomy`))

circles <- bind_rows(
  mutate(circle_xy(-0.5, 0, 1), set = "NCBI label"),
  mutate(circle_xy( 0.5, 0, 1), set = "GTDB species")
)
counts <- data.frame(x = c(-1.0, 0, 1.0), y = 0.12,
                     lab = c(nrow(mix) - n_both, n_both, nrow(allo) - n_both))
notes <- data.frame(x = c(-1.0, 0, 1.0), y = -0.16,
                    lab = c("other species,\nwrong label", "both agree", "right species,\nfiled elsewhere"))
heads <- data.frame(
  x = c(-1.1, 1.1), y = 1.3,
  lab = c(paste0("NCBI label: P. putida\n", nrow(mix), " genomes, ", n_sp, " species"),
          paste0("GTDB species: P. alloputida\n", nrow(allo), " genomes, 1 species"))
)
p5 <- ggplot() +
  geom_polygon(data = circles, aes(x, y, group = set, fill = set),
               alpha = 0.45, colour = INK, linewidth = 0.4) +
  geom_text(data = counts, aes(x, y, label = lab), size = 6, fontface = "bold") +
  geom_text(data = notes, aes(x, y, label = lab), size = 2.9, lineheight = 1.05, vjust = 1) +
  geom_text(data = heads, aes(x, y, label = lab), size = 3.2, lineheight = 1.1) +
  scale_fill_manual(values = c("NCBI label" = CORAL, "GTDB species" = TEAL)) +
  coord_equal(clip = "off") + labs(tag = "a") + theme_void() +
  theme(legend.position = "none", plot.tag = element_text(face = "bold", size = 12),
        plot.margin = margin(10, 10, 6, 10))
save_grid(list(p5, p1), list(c(1, 1, 1), c(1, 2, 2)), nrow = 1, ncol = 2,
          name = "fig3_label_overlap", w = 12, h = 4.2)

cat("Figures 3, 4, 6 and S1 written to", figs, "\n")
