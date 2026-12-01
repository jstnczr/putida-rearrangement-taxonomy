# Figure 5: every genome in each pool, grouped by the genoform it was clustered into (step 7).
.args <- commandArgs(trailingOnly = FALSE)
source(file.path(dirname(normalizePath(sub("--file=", "", .args[grep("--file=", .args)]))), "theme_pub.R"))

read_pool <- function(pool) {
  d <- read_tsv(file.path(res, paste0("clusters_", pool, ".tsv")), show_col_types = FALSE)
  sizes <- d |> count(cluster) |> mutate(loc = cluster == "LOC") |> arrange(loc, desc(n))
  n_gf <- sum(!sizes$loc)
  title <- if (pool == "mixed") "bold('a   Mixed NCBI set')" else "bold('b   ')*bolditalic('P. alloputida')"
  d |>
    mutate(cluster = factor(cluster, sizes$cluster),
           kind = case_when(cluster == "LOC" ~ "loc",
                            grepl("alloputida$", species) ~ "allo",
                            TRUE ~ "other"),
           panel = title,
           tally = sprintf("%d genoforms\n%d genomes", n_gf, nrow(d)),
           x = paste(pool, cluster)) |>
    arrange(cluster, kind, accession) |>
    group_by(cluster) |> mutate(y = row_number()) |> ungroup() |>
    mutate(x = factor(x, paste(pool, levels(cluster))))
}
d <- bind_rows(read_pool("mixed"), read_pool("alloputida")) |>
  mutate(panel = factor(panel, unique(panel)))

p6 <- ggplot(d, aes(x, y, fill = kind)) +
  geom_point(shape = 21, size = 3.2, colour = INK, stroke = 0.4) +
  geom_text(data = distinct(d, panel, tally), aes(x = Inf, y = Inf, label = tally),
            inherit.aes = FALSE, hjust = 1.05, vjust = 1.2, size = 3, lineheight = 1) +
  facet_grid(~panel, scales = "free_x", space = "free_x", labeller = label_parsed) +
  scale_x_discrete(labels = function(v) sub("^\\S+ ", "", v)) +
  scale_y_continuous(breaks = scales::breaks_pretty(), expand = expansion(add = c(0.8, 2))) +
  scale_fill_manual(values = c(allo = TEAL, other = CORAL, loc = "white"),
                    breaks = c("allo", "other", "loc"),
                    labels = expression(italic("P. alloputida"), "Other GTDB species",
                                        "LOC, not counted")) +
  labs(x = "Genoform, largest to smallest", y = "Genomes") +
  theme(legend.position = "bottom", panel.spacing = unit(0.8, "cm"), strip.clip = "off",
        axis.text.x = element_text(size = 7))
save(p6, "fig5_genoform_groups", w = 7.5, h = 3.4)

cat("Figure 5 written to", figs, "\n")
