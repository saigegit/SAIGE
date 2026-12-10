#!/usr/bin/env Rscript
# Regenerate tests/reference/*.tsv. Only do this when a change is INTENDED to alter numerical
# results (and say so in NEWS.md): the reference files are the "known good" outputs that
# test_reference_values.R compares against.
# Usage: Rscript tests/make_reference.R [path/to/repo]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])), "helpers.R"))
source(file.path(repo, "tests", "reference_cases.R"))
dir.create(file.path(repo, "tests", "reference"), showWarnings = FALSE)
res <- run_reference_cases()
for (n in names(res)) {
  write.table(res[[n]], file.path(repo, "tests", "reference", paste0(n, ".tsv")), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
  cat("wrote", n, nrow(res[[n]]), "rows\n")
}
unlink(tmpdir, recursive = TRUE)
