## Plots the Ising diagnostics from experiments/ising/results/.
## Run from the repository root:  Rscript experiments/ising/plot_results.R

library(ggplot2)
library(dplyr)
library(tidyr)

out_dir <- file.path("experiments", "ising", "results")

# ---- Read the three runs ---------------------------------------------------
eps   <- c(0, -1, -3)   # panel order: converging -> not converging
files <- file.path(out_dir, sprintf("diagnostic_convergence_eps_%d_n_tot_10000.csv", eps))

df <- bind_rows(lapply(seq_along(eps), function(i) {
  read.csv(files[i]) |> mutate(eps = eps[i])
})) |>
  mutate(eps = factor(eps, levels = eps,
                      labels = paste0("epsilon == ", eps)))

diag_cols <- c("GKSD", "ZKSD", "DKSD", "TV", "RF_GKSD")

long <- df |>
  pivot_longer(all_of(diag_cols), names_to = "Diagnostic", values_to = "value") |>
  mutate(Diagnostic = factor(Diagnostic, levels = diag_cols)) |>
  filter(value > 0)   # exact zeros can't go on a log axis

# n^{-1} reference line, anchored at ZKSD's value at the smallest n
ref <- df |>
  group_by(eps) |>
  mutate(value = ZKSD[which.min(Samples)] * min(Samples) / Samples) |>
  ungroup() |>
  select(eps, Samples, value)

# ---- Plot ------------------------------------------------------------------
cols   <- c(GKSD = "#2a78d6", ZKSD = "#eb6834", DKSD = "#1baf7a",
            TV = "#eda100", RF_GKSD = "#e87ba4")
shapes <- c(GKSD = 16, ZKSD = 15, DKSD = 17, TV = 18, RF_GKSD = 25)

p <- ggplot(long, aes(Samples, value, colour = Diagnostic, shape = Diagnostic)) +
  geom_line(data = ref, aes(Samples, value), inherit.aes = FALSE,
            linetype = "dashed", colour = "grey45", linewidth = 0.5) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2, fill = cols["RF_GKSD"]) +
  facet_wrap(~ eps, nrow = 1, labeller = label_parsed) +
  scale_x_log10(breaks = 10^(1:4), labels = scales::label_log()) +
  scale_y_log10(labels = scales::label_log()) +
  scale_colour_manual(values = cols, labels = sub("_", "-", diag_cols)) +
  scale_shape_manual(values = shapes, labels = sub("_", "-", diag_cols)) +
  labs(x = expression("Sample size " * italic(n)), y = "Diagnostic value",
       colour = NULL, shape = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.background = element_blank())

print(p)
ggsave(file.path(out_dir, "diagnostics_convergence.pdf"), p, width = 12, height = 4)