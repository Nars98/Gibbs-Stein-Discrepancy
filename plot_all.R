## BVS: per-scenario GS vs TGS and normalised plots (legend in bvs_legend.png). Ising: all discrepancies (linear and log-log), one panel per eps,
## with the legend saved separately. All figures are PNG.
## Run from the repository root:  Rscript plot_all.R

library(ggplot2)
library(dplyr)
library(tidyr)

bvs_dir   <- file.path("experiments", "bvs", "results")
ising_dir <- file.path("experiments", "ising", "results")

theme_set(theme_bw(base_size = 11) +
            theme(legend.position = "bottom",
                  panel.grid.minor = element_blank(),
                  strip.background = element_blank()))

save_png <- function(file, plot, width, height) {
  ggsave(file, plot, width = width, height = height, dpi = 300, bg = "white")
}

bvs_metrics <- c("GKSD", "RF-GKSD", "Linear GSD", "Lin + pairwise GSD", "TV distance", "PIP distance")
bvs_cols    <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "black", "#e87ba4"), bvs_metrics)
bvs_shp     <- setNames(c(16, 17, 15, 3, 7, 8), bvs_metrics)
bvs_lty     <- setNames(c("solid", "solid", "solid", "solid", "dotted", "solid"), bvs_metrics)
bvs_labs    <- list("GKSD", "RF-GKSD", "Linear GSD", "Lin + pairwise GSD", "TV distance", "PIP distance")
bvs_scales  <- list(
  scale_colour_manual(values = bvs_cols, breaks = bvs_metrics, labels = bvs_labs),
  scale_shape_manual(values = bvs_shp, breaks = bvs_metrics, labels = bvs_labs),
  scale_linetype_manual(values = bvs_lty, breaks = bvs_metrics, labels = bvs_labs),
  labs(colour = NULL, shape = NULL, linetype = NULL)
)

bvs_files <- list.files(bvs_dir, pattern = "^bvs_curves_scenario_[0-9]+\\.csv$", full.names = TRUE)
if (length(bvs_files) == 0) message("No BVS result files in ", bvs_dir)

for (f in bvs_files) {
  s <- sub("^bvs_curves_scenario_([0-9]+)\\.csv$", "\\1", basename(f))
  long <- read.csv(f, check.names = FALSE) |>
    pivot_longer(all_of(bvs_metrics), names_to = "Metric", values_to = "value") |>
    mutate(Metric = factor(Metric, levels = bvs_metrics))

  p1 <- ggplot(long, aes(Cost, value, colour = Sampler, shape = Sampler)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    facet_wrap(~ Metric, nrow = 2, scales = "free_y") +
    scale_x_log10(labels = scales::label_log()) +
    expand_limits(y = 0) +
    scale_colour_manual(values = c(GS = "blue", TGS = "red")) +
    labs(x = expression("Cost (GS steps; TGS: " * italic(n) %*% italic(p) * ")"),
         y = NULL, colour = NULL, shape = NULL)
  save_png(file.path(bvs_dir, paste0("bvs_scenario_", s, "_gs_vs_tgs.png")), p1, width = 10, height = 6)

  p2 <- long |>
    group_by(Sampler, Metric) |>
    mutate(value = value / max(value, na.rm = TRUE)) |>
    ungroup() |>
    ggplot(aes(Samples, value, colour = Metric, shape = Metric, linetype = Metric)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2.2, stroke = 0.9) +
    facet_wrap(~ Sampler, nrow = 1, scales = "free_x",
               labeller = as_labeller(c(GS = "Gibbs sampler", TGS = "Tempered Gibbs"))) +
    scale_x_log10(labels = scales::label_log()) +
    bvs_scales +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = expression("Number of samples " * italic(n)), y = "Metric / its maximum") +
    theme_bw(base_size = 14) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), strip.background = element_blank())
  save_png(file.path(bvs_dir, paste0("bvs_scenario_", s, "_normalised.png")), p2, width = 8.6, height = 3.2)

  cat("BVS scenario", s, "plotted\n")
}

if (length(bvs_files) > 0) {
  bvs_leg_plot <- read.csv(bvs_files[1], check.names = FALSE) |>
    pivot_longer(all_of(bvs_metrics), names_to = "Metric", values_to = "value") |>
    mutate(Metric = factor(Metric, levels = bvs_metrics)) |>
    ggplot(aes(Samples, value, colour = Metric, shape = Metric, linetype = Metric)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.2, stroke = 0.9) +
    bvs_scales +
    theme_void(base_size = 12) +
    theme(legend.position = "right", legend.key.width = unit(2, "lines"), legend.key.height = unit(1.1, "lines")) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))
  g <- ggplotGrob(bvs_leg_plot)
  leg_b <- g$grobs[[grep("^guide-box", sapply(g$grobs, function(x) x$name))[1]]]
  png(file.path(bvs_dir, "bvs_legend.png"), width = 2.1, height = 1.75, units = "in", res = 300, bg = "white")
  grid::grid.newpage()
  grid::grid.draw(leg_b)
  invisible(dev.off())
}

diag_cols  <- c("GKSD", "ZKSD", "DKSD", "RF_GKSD", "TV")
diag_labs  <- c("GKSD", "ZKSD", "DKSD", "RF-GKSD", "TV")
ising_cols <- c(GKSD = "#2a78d6", ZKSD = "#eb6834", DKSD = "#1baf7a", RF_GKSD = "#e87ba4", TV = "#eda100")
ising_shp  <- c(GKSD = 16, ZKSD = 15, DKSD = 17, RF_GKSD = 25, TV = 18)
ising_scales <- list(
  geom_line(linewidth = 0.8),
  geom_point(size = 2, fill = ising_cols["RF_GKSD"]),
  scale_colour_manual(values = ising_cols, breaks = diag_cols, labels = diag_labs),
  scale_shape_manual(values = ising_shp, breaks = diag_cols, labels = diag_labs),
  labs(colour = NULL, shape = NULL)
)

ising_files <- list.files(ising_dir, pattern = "^diagnostic_convergence_eps_-?[0-9]+_n_tot_[0-9]+\\.csv$",
                          full.names = TRUE)
if (length(ising_files) == 0) message("No Ising result files in ", ising_dir)

ising <- bind_rows(lapply(ising_files, function(f) {
  read.csv(f) |>
    mutate(eps   = as.numeric(sub(".*_eps_(-?[0-9]+)_n_tot_.*", "\\1", basename(f))),
           n_tot = as.numeric(sub(".*_n_tot_([0-9]+)\\.csv$", "\\1", basename(f))))
}))

for (nt in sort(unique(ising$n_tot))) {
  d <- ising |> filter(n_tot == nt)
  eps_levels <- sort(unique(d$eps), decreasing = TRUE)

  long <- d |>
    pivot_longer(all_of(diag_cols), names_to = "Diagnostic", values_to = "value") |>
    mutate(Diagnostic = factor(Diagnostic, levels = diag_cols),
           eps = factor(eps, levels = eps_levels, labels = paste0("epsilon == ", eps_levels)))

  p_log <- ggplot(filter(long, value > 0), aes(Samples, value, colour = Diagnostic, shape = Diagnostic)) +
    ising_scales +
    facet_wrap(~ eps, nrow = 1, labeller = label_parsed) +
    scale_x_log10(labels = scales::label_log()) +
    scale_y_log10(labels = scales::label_log()) +
    labs(x = expression("Sample size " * italic(n)), y = "Diagnostic value") +
    theme(legend.position = "none")

  p_lin <- long |>
    group_by(eps, Diagnostic) |>
    mutate(value = value / max(value)) |>
    ungroup() |>
    ggplot(aes(Samples, value, colour = Diagnostic, shape = Diagnostic)) +
    ising_scales +
    facet_wrap(~ eps, nrow = 1, labeller = label_parsed) +
    scale_x_continuous(labels = scales::label_comma()) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = expression("Sample size " * italic(n)), y = "Diagnostic / its maximum") +
    theme(legend.position = "none")

  save_png(file.path(ising_dir, paste0("ising_all_discrepancies_log_n_tot_", nt, ".png")),
           p_log, width = 4 * length(eps_levels), height = 3.6)
  save_png(file.path(ising_dir, paste0("ising_all_discrepancies_linear_n_tot_", nt, ".png")),
           p_lin, width = 4 * length(eps_levels), height = 3.6)
  cat("Ising n_tot =", nt, "plotted\n")
}

leg_plot <- ggplot(ising |> pivot_longer(all_of(diag_cols), names_to = "Diagnostic", values_to = "value") |>
                     mutate(Diagnostic = factor(Diagnostic, levels = diag_cols)),
                   aes(Samples, value, colour = Diagnostic, shape = Diagnostic)) +
  ising_scales +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "lines")) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
g <- ggplotGrob(leg_plot)
leg <- g$grobs[[grep("^guide-box", sapply(g$grobs, function(x) x$name))[1]]]
png(file.path(ising_dir, "ising_legend.png"), width = 6, height = 0.45, units = "in", res = 300, bg = "white")
grid::grid.newpage()
grid::grid.draw(leg)
invisible(dev.off())

leg_plot_v <- leg_plot +
  theme(legend.position = "right", legend.key.height = unit(1.2, "lines")) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
g <- ggplotGrob(leg_plot_v)
leg_v <- g$grobs[[grep("^guide-box", sapply(g$grobs, function(x) x$name))[1]]]
png(file.path(ising_dir, "ising_legend_vertical.png"), width = 1.15, height = 1.55, units = "in", res = 300, bg = "white")
grid::grid.newpage()
grid::grid.draw(leg_v)
invisible(dev.off())
