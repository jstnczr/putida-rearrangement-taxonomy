# Step 8: every figure, made only from the tables in data/lists/ and results/.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr); library(tidyr)
})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
repo <- Sys.getenv("REPO", unset = dirname(here))
res  <- file.path(repo, "results"); figs <- file.path(repo, "figures")
dir.create(figs, showWarnings = FALSE)
save <- function(p, name, w = 6, h = 4) {
  ggsave(file.path(figs, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(figs, paste0(name, ".pdf")), p, width = w, height = h)
}
theme_set(theme_classic(base_size = 11))

# Survey benchmarks, calculated from D'Iorio & Dewar (2022) data repository,
# curated_data/results_summary.csv (genoforms / synced genomes, 247 species)
bench <- tibble(
  value = c(0.17, 0.30, 0.55, 0.62),
  label = c("survey median", "75th percentile", "90th percentile", "\"P. putida\" in survey")
)

# Fig 1: what NCBI calls the genomes GTDB assigns to P. alloputida
gtdb <- read_csv(file.path(repo, "data/lists/alloputida_gtdb.csv"), show_col_types = FALSE) |>
  filter(`Assembly Level` == "Complete Genome") |>
  mutate(ncbi = sub(".*s__", "", `NCBI Taxonomy`),
         ncbi = ifelse(ncbi == "" | is.na(ncbi), "no species given", ncbi)) |>
  count(ncbi) |> mutate(ncbi = reorder(ncbi, n))
p1 <- ggplot(gtdb, aes(n, ncbi)) + geom_col(fill = "grey40") +
  geom_text(aes(label = n), hjust = -0.3, size = 3.5) +
  labs(x = "Complete genomes", y = "NCBI species label",
       title = "NCBI labels of genomes GTDB assigns to P. alloputida") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12)))
save(p1, "fig1_label_mismatch")

# Fig 2: main result
sc <- read_csv(file.path(res, "subsample_scores.csv"), show_col_types = FALSE) |>
  mutate(pool = recode(pool, mixed = "Mixed NCBI \"P. putida\"", alloputida = "P. alloputida only"))
p2 <- ggplot(sc, aes(pool, score)) +
  geom_violin(fill = "grey85", colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  geom_jitter(width = 0.06, size = 0.8, alpha = 0.5) +
  geom_hline(data = bench, aes(yintercept = value), linetype = "dashed", colour = "grey60") +
  geom_text(data = bench, aes(x = 2.5, y = value, label = label),
            inherit.aes = FALSE, hjust = 1, vjust = -0.4, size = 2.8, colour = "grey40") +
  labs(x = NULL, y = "Arrangements per genome",
       title = "Rearrangement score, 100 random subsets of 20 genomes")
save(p2, "fig2_main_result")

# Fig 3: does mixing in more species raise the score?
p3 <- sc |> filter(grepl("Mixed", pool)) |>
  ggplot(aes(n_species, score)) + geom_jitter(width = 0.1, height = 0, alpha = 0.6) +
  labs(x = "GTDB species in subset", y = "Arrangements per genome",
       title = "Mixed subsets: species count vs score")
save(p3, "fig3_species_vs_score")

# Fig 4: are flips concentrated between species?
perm_file <- file.path(res, "flip_permutations.csv")
if (file.exists(perm_file)) {
  perm <- read_csv(perm_file, show_col_types = FALSE)
  obs <- as.numeric(sub(".*= ([0-9.]+) \\(label.*", "\\1",
          grep("'different' pairs", readLines(file.path(res, "summary.txt")), value = TRUE)))
  p4 <- ggplot(perm, aes(shuffled_share_between)) +
    geom_histogram(bins = 30, fill = "grey70") +
    geom_vline(xintercept = obs, colour = "black", linewidth = 1) +
    labs(x = "Share of rearranged pairs that are between species",
         y = "Label shuffles", title = "Observed (line) vs 1,000 label shuffles")
  save(p4, "fig4_where_flips_happen")
}
cat("Figures written to", figs, "\n")

# Fig 5: how the two genome lists overlap. Counts come from the CSVs, not hardcoded.
circle_xy <- function(cx, cy, r, n = 240) {
  a <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(a), y = cy + r * sin(a))
}
acc_key <- function(acc) sub("\\..*$", "", sub("^[^_]+_", "", acc))
read_set <- function(f) {
  read_csv(file.path(repo, "data/lists", f), show_col_types = FALSE) |>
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
counts <- data.frame(
  x = c(-1.0, 0, 1.0), y = 0.12,
  lab = c(nrow(mix) - n_both, n_both, nrow(allo) - n_both)
)
notes <- data.frame(
  x = c(-1.0, 0, 1.0), y = -0.16,
  lab = c("other species,\nwrong label", "both agree", "right species,\nfiled elsewhere")
)
heads <- data.frame(
  x = c(-1.1, 1.1), y = 1.3,
  lab = c(paste0("NCBI says P. putida\n", nrow(mix), " genomes, ", n_sp, " species"),
          paste0("GTDB says P. alloputida\n", nrow(allo), " genomes, 1 species"))
)
p5 <- ggplot() +
  geom_polygon(data = circles, aes(x, y, group = set, fill = set),
               alpha = 0.45, colour = "grey30", linewidth = 0.3) +
  geom_text(data = counts, aes(x, y, label = lab), size = 6) +
  geom_text(data = notes, aes(x, y, label = lab), size = 2.9,
            colour = "grey25", lineheight = 1.05, vjust = 1) +
  geom_text(data = heads, aes(x, y, label = lab), size = 3.2, lineheight = 1.1) +
  scale_fill_manual(values = c("NCBI label" = "#D85A30", "GTDB species" = "#1D9E75")) +
  coord_equal(clip = "off") + theme_void() + theme(legend.position = "none")
save(p5, "fig5_label_overlap", w = 6.5, h = 4)
