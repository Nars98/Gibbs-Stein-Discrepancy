## Runs BVS (scenarios 1-3), Ising (eps = 0, -1, -3) and plot_all.R. From the repository root: Rscript run_all.R

if (!file.exists("setup.R")) stop("Working directory must be the repository root (currently: ", getwd(), ")")

rscript <- file.path(R.home("bin"), "Rscript")
dir.create("logs", showWarnings = FALSE)

run <- function(script, args, log_name) {
  log_file <- file.path("logs", log_name)
  cat(format(Sys.time(), "%H:%M:%S"), " ", script, " ", paste(args, collapse = " "),
      "  (log: ", log_file, ")\n", sep = "")
  status <- system2(rscript, c(script, args), stdout = log_file, stderr = log_file)
  if (!identical(status, 0L)) stop(script, " ", paste(args, collapse = " "),
                                   " failed; see ", log_file)
}

for (s in 1:3) {
  run("experiments/bvs/bvs_final.R", s, paste0("bvs_scenario_", s, ".log"))
}

n_tot <- 10000
for (eps in c(0, -1, -3)) {
  run("experiments/ising/ising_exp.R", c(n_tot, eps),
      paste0("ising_eps_", eps, "_n_tot_", n_tot, ".log"))
}

run("plot_all.R", character(0), "plot_all.log")
cat(format(Sys.time(), "%H:%M:%S"), " done\n", sep = "")
