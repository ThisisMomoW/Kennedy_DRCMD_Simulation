# Usage: Rscript diagnostics/drcmd_score_replacements/run.R [smoke|all]
source("R/load.R")
source("diagnostics/drcmd_score_replacements/functions.R")
manifest <- check_study()
stopifnot(file.exists("maintenance/readability_20261203/SOURCE_VERIFIED"))
output <- "diagnostics/drcmd_score_replacements/results"
dir.create(file.path(output, "checkpoints"), recursive = TRUE, showWarnings = FALSE)
settings <- subset(manifest$settings, group == 1 & n == 500 & level %in% c(1, 3, 5))
indices <- which(manifest$jobs$setting %in% which(manifest$settings$scenario %in% settings$scenario))
mode <- commandArgs(TRUE)
if (length(mode) && mode[1] == "smoke") {
  keys <- c("e01_r0001", "e03_r0116", "e05_r0087")
  indices <- indices[manifest$jobs$key[indices] %in% keys]
}
source_files <- c("diagnostics/drcmd_score_replacements/functions.R", "diagnostics/drcmd_score_replacements/run.R")
source_hashes <- tools::md5sum(source_files)
original_results <- read.csv("results/replicates.csv")
for (index in indices) {
  key <- manifest$jobs$key[index]
  checkpoint <- file.path(output, "checkpoints", paste0(key, ".rds"))
  if (file.exists(checkpoint)) {
    previous <- readRDS(checkpoint)
    stopifnot(identical(previous$source_hashes, source_hashes))
    stopifnot(identical(previous$input_hashes, tools::md5sum(names(previous$input_hashes))))
    next
  }
  start <- proc.time()[3]
  diagnostic <- diagnose_saved_attempt(index, manifest, original_results)
  diagnostic$seconds <- unname(proc.time()[3] - start)
  diagnostic$source_hashes <- source_hashes
  stopifnot(identical(diagnostic$input_hashes, tools::md5sum(names(diagnostic$input_hashes))))
  atomic_save(diagnostic, checkpoint)
  cat(key, "baseline verified; five score versions and Kennedy context saved\n")
  flush.console()
}
write.csv(settings, file.path(output, "settings.csv"), row.names = FALSE)
write.csv(software_info(), file.path(output, "software.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "session_info.txt"))
