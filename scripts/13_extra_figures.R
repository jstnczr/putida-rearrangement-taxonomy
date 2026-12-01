# Step 13: pipeline controls figure and dose-response figure (poster Figures 3 and 6).
# Reads results/controls_check.tsv (step 6) and results/dose_response.csv (step 12).
.args <- commandArgs(trailingOnly = FALSE)
source(file.path(dirname(normalizePath(sub("--file=", "", .args[grep("--file=", .args)]))), "theme_pub.R"))

# Figure: controls. Each KT2440 control (step 4) against the real KT2440 chromosome.
ctrl_desc <- c(
  ctrl_self    = "Identical copy",
  ctrl_shift   = "Start point moved 1 Mb",
  ctrl_revcomp = "Whole chromosome reversed",
  ctrl_inv30k  = "30 kb section flipped",
  ctrl_inv500k = "500 kb section flipped"
)
verdict_lab <- c(collinear = "Collinear", inverted = "Inversion over 50 kb")
ck <- read_tsv(file.path(res, "controls_check.tsv"), show_col_types = FALSE) |>
  mutate(desc = factor(ctrl_desc[control], rev(ctrl_desc))) |>
  select(desc, Expected = expected_verdict, `Pipeline call` = verdict, pass) |>
  pivot_longer(c(Expected, `Pipeline call`), names_to = "col", values_to = "verdict") |>
  mutate(col = factor(col, c("Expected", "Pipeline call")),
         verdict = verdict_lab[verdict])
ticks <- ck |> filter(col == "Pipeline call") |>
  mutate(mark = ifelse(pass, "Pass", "Fail"))
p_ctrl <- ggplot(ck, aes(col, desc, fill = verdict)) +
  geom_tile(colour = "white", linewidth = 1.2, width = 0.95, height = 0.9) +
  geom_text(aes(label = verdict), size = 3, colour = ifelse(ck$verdict == "Collinear", INK, "white")) +
  geom_text(data = ticks, aes(x = 2.68, y = desc, label = mark), inherit.aes = FALSE,
            size = 3.2, colour = TEAL, fontface = "bold") +
  scale_fill_manual(values = c("Collinear" = GREY, "Inversion over 50 kb" = PURPLE), guide = "none") +
  scale_x_discrete(position = "top", expand = expansion(add = c(0.5, 0.9))) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold"))
save(p_ctrl, "fig_controls", w = 5, h = 2.6)

# Figure: dose-response. Groups of 12 genomes from the mixed pool, k from other species.
dose_file <- file.path(res, "dose_response.csv")
if (file.exists(dose_file)) {
  dr <- read_csv(dose_file, show_col_types = FALSE)
  drs <- dr |> group_by(n_other) |>
    summarise(med = median(score), lo = quantile(score, 0.025), hi = quantile(score, 0.975),
              .groups = "drop")
  p_dose <- ggplot(dr, aes(n_other, score)) +
    geom_ribbon(data = drs, aes(n_other, ymin = lo, ymax = hi), inherit.aes = FALSE,
                fill = CORAL, alpha = 0.18) +
    geom_jitter(width = 0.15, height = 0.008, size = 0.6, alpha = 0.25, colour = CORAL) +
    geom_line(data = drs, aes(n_other, med), colour = INK, linewidth = 0.7) +
    geom_point(data = drs, aes(n_other, med), colour = INK, size = 1.8) +
    scale_x_continuous(breaks = 0:12,
                       sec.axis = sec_axis(~ 12 - ., breaks = 0:12,
                                           name = expression(italic("P. alloputida") ~ "genomes"))) +
    scale_y_continuous(limits = c(0, 1.02), expand = expansion(mult = c(0, 0))) +
    labs(x = "Other-species genomes in a group of 12", y = "Genoforms per genome")
  save(p_dose, "fig_dose_response", w = 5.5, h = 3.8)
}

cat("Control and dose-response figures written to", figs, "\n")
