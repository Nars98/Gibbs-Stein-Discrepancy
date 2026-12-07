## ============================================================
## Normalised discrepancy plots + LaTeX/CSV summary table
##
## Inputs expected in the calling environment (as in your pipeline):
##   idx                                : vector of sample sizes n
##   gksd_stats_gs,  gksd_stats_tgs     : GKSD  (GS vs TGS)
##   rf_stat_gs,     rf_stat_tgs        : RF-GKSD (GS vs TGS)
##   tv_stats_gs,    tv_stats_tgs       : TV distance (GS vs TGS)
##
## Two variables you supply per run:
##   scenario  : scenario number/id  (e.g. 1, "1", "A3")
##   SNR       : signal-to-noise ratio (e.g. 5, 10)
##
## Output (written to out_dir, default "."):
##   discrepancy_plots_scenario<scenario>_SNR<SNR>.pdf
##   discrepancy_table_scenario<scenario>_SNR<SNR>.tex
##   discrepancy_table_scenario<scenario>_SNR<SNR>.csv
## ============================================================

save_discrepancy_summary <- function(
    scenario, SNR,
    idx,
    gksd_stats_gs, gksd_stats_tgs,
    rf_stat_gs,    rf_stat_tgs,
    tv_stats_gs,   tv_stats_tgs,
    out_dir = ".",
    col_gs  = "#1B4F72",   # colour for GS
    col_tgs = "#C0392B"    # colour for TGS
) {

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  tag <- paste0("scenario", scenario, "_SNR", SNR)

  ## ---- normalisation: each series scaled by its own max over idx ----
  ## (puts GKSD / RF-GKSD / TV, which live on very different scales,
  ##  onto a common [0,1]-ish axis so decay *shape* is comparable)
  normalise <- function(x) {
    m <- max(x, na.rm = TRUE)
    if (!is.finite(m) || m == 0) return(x)
    x / m
  }

  gksd_gs_n  <- normalise(gksd_stats_gs)
  gksd_tgs_n <- normalise(gksd_stats_tgs)
  rf_gs_n    <- normalise(rf_stat_gs)
  rf_tgs_n   <- normalise(rf_stat_tgs)
  tv_gs_n    <- normalise(tv_stats_gs)
  tv_tgs_n   <- normalise(tv_stats_tgs)

  ## ---- plots: 1 x 3 panel, colour-coded GS vs TGS, normalised y-axis ----
  pdf_path <- file.path(out_dir, paste0("discrepancy_plots_", tag, ".pdf"))
  pdf(pdf_path, width = 12, height = 4.2)
  op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))

  plot(idx, gksd_gs_n, type = "b", pch = 16, col = col_gs,
       ylim = c(0, 1.05), xlab = "Number of samples (n)",
       ylab = "Normalised GKSD", main = "GKSD (normalised)")
  lines(idx, gksd_tgs_n, type = "b", pch = 17, col = col_tgs)
  legend("topright", legend = c("GS", "TGS"), pch = c(16, 17),
         col = c(col_gs, col_tgs), lty = 1, bty = "n")

  plot(idx, rf_gs_n, type = "b", pch = 16, col = col_gs,
       ylim = c(0, 1.05), xlab = "Number of samples (n)",
       ylab = "Normalised RF-GKSD", main = "RF-GKSD (normalised)")
  lines(idx, rf_tgs_n, type = "b", pch = 17, col = col_tgs)
  legend("topright", legend = c("GS", "TGS"), pch = c(16, 17),
         col = c(col_gs, col_tgs), lty = 1, bty = "n")

  plot(idx, tv_gs_n, type = "b", pch = 16, col = col_gs,
       ylim = c(0, 1.05), xlab = "Number of samples (n)",
       ylab = "Normalised TV distance", main = "TV Distance (normalised)")
  lines(idx, tv_tgs_n, type = "b", pch = 17, col = col_tgs)
  legend("topright", legend = c("GS", "TGS"), pch = c(16, 17),
         col = c(col_gs, col_tgs), lty = 1, bty = "n")

  mtext(paste0("Scenario ", scenario, ", SNR = ", SNR),
        outer = TRUE, line = -1.3, cex = 1.05, font = 2)
  par(op)
  dev.off()

  ## ---- final table (raw, un-normalised values at the largest n) ----
  n_final <- idx[length(idx)]
  final_table <- data.frame(
    Scenario = scenario,
    SNR      = SNR,
    n        = n_final,
    Method   = c("GS", "TGS"),
    GKSD     = c(gksd_stats_gs[length(idx)], gksd_stats_tgs[length(idx)]),
    RF_GKSD  = c(rf_stat_gs[length(idx)],    rf_stat_tgs[length(idx)]),
    TV       = c(tv_stats_gs[length(idx)],   tv_stats_tgs[length(idx)])
  )

  ## ---- CSV ----
  csv_path <- file.path(out_dir, paste0("discrepancy_table_", tag, ".csv"))
  write.csv(final_table, csv_path, row.names = FALSE)

  ## ---- LaTeX (no external package dependency, e.g. no xtable needed) ----
  fmt_num <- function(x) formatC(x, format = "e", digits = 3)

  tex_lines <- c(
    "\\begin{table}[ht]",
    "\\centering",
    sprintf("\\caption{Discrepancy diagnostics at $n = %s$ (Scenario %s, SNR = %s).}",
            n_final, scenario, SNR),
    sprintf("\\label{tab:discrepancy_%s}", tag),
    "\\begin{tabular}{lccc}",
    "\\toprule",
    "Method & GKSD & RF-GKSD & TV \\\\",
    "\\midrule",
    sprintf("GS  & %s & %s & %s \\\\",
            fmt_num(final_table$GKSD[1]), fmt_num(final_table$RF_GKSD[1]),
            fmt_num(final_table$TV[1])),
    sprintf("TGS & %s & %s & %s \\\\",
            fmt_num(final_table$GKSD[2]), fmt_num(final_table$RF_GKSD[2]),
            fmt_num(final_table$TV[2])),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}"
  )

  tex_path <- file.path(out_dir, paste0("discrepancy_table_", tag, ".tex"))
  writeLines(tex_lines, tex_path)

  invisible(list(pdf = pdf_path, csv = csv_path, tex = tex_path, table = final_table))
}

## ---- Example call (uncomment and set your two input variables) ----
# scenario <- 1
# SNR      <- 5
# save_discrepancy_summary(
#   scenario = scenario, SNR = SNR,
#   idx = idx,
#   gksd_stats_gs = gksd_stats_gs, gksd_stats_tgs = gksd_stats_tgs,
#   rf_stat_gs    = rf_stat_gs,    rf_stat_tgs    = rf_stat_tgs,
#   tv_stats_gs   = tv_stats_gs,   tv_stats_tgs   = tv_stats_tgs,
#   out_dir = "results"
# )
