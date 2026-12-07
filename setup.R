## Loads utils/, gksd/ and alt_stein/. Run all scripts from the repository root.

if (!file.exists("setup.R") || !dir.exists("gksd")) {
  stop("Working directory must be the repository root (currently: ", getwd(), ")")
}

for (dir in c("utils", "gksd", "alt_stein")) {
  for (f in list.files(dir, pattern = "\\.R$", full.names = TRUE)) {
    source(f)
  }
}
rm(dir, f)
