# Seal a compatibility record only after the numerical replay checks pass.
source("R/load.R")
source("extensions/drcmd_eem/cli.R")
directory <- "maintenance/readability_20261203"
stopifnot(file.exists(file.path(directory, "NUMERICALLY_VERIFIED")))
tested_sources <- readRDS(file.path(directory, "tested_sources.rds"))
stopifnot(identical(tested_sources, tools::md5sum(names(tested_sources))))
original <- readRDS(file.path(directory, "original/results/manifest.rds"))
eem_original <- readRDS(file.path(directory, "original/results/drcmd_eem_v1/manifest.rds"))
stopifnot(identical(original, readRDS("results/manifest.rds")))
stopifnot(identical(eem_original, readRDS("results/drcmd_eem_v1/manifest.rds")))

# Restore only the historical snapshot's two trailing newlines, not the live code.
wrapper <- file.path(directory, "original/extensions/drcmd_eem/estimator.R")
historical_wrapper <- file.path(directory, "historical_eem_estimator.R")
bytes <- readBin(wrapper, "raw", file.info(wrapper)$size)
writeBin(c(bytes, charToRaw("\n\n")), historical_wrapper)
stopifnot(unname(tools::md5sum(historical_wrapper)) ==
          unname(eem_original$sources["extensions/drcmd_eem/estimator.R"]))

inventory <- read.csv(file.path(directory, "original_inventory.csv"))
archive_files <- c(file.path(directory, "original", inventory$path),
  file.path(directory, "original/results/manifest.rds"),
  file.path(directory, "original/results/drcmd_eem_v1/manifest.rds"), historical_wrapper)
archive <- tools::md5sum(archive_files)
stopifnot(identical(unname(head(archive, nrow(inventory))), inventory$md5))

revision <- list(
  base = list(original = original$sources, current = source_fingerprints()),
  eem = list(original = eem_original$sources, current = eem_sources()),
  protected = list(original = eem_original$protected,
    current = tools::md5sum(names(eem_original$protected))),
  archive = archive,
  evidence = tools::md5sum(file.path(directory, c("NUMERICALLY_VERIFIED", "dataset_checks.csv", "fit_checks.csv"))),
  missing_generated_file = "reports/Kennedy_DR_CMD_Simulation_Report.tex",
  original_commit = readLines(file.path(directory, "git_commit.txt"))
)
missing_files <- names(revision$protected$current)[is.na(revision$protected$current)]
stopifnot(identical(missing_files, revision$missing_generated_file))
saveRDS(revision, file.path(directory, "validated_revision.rds"))

changes <- do.call(rbind, lapply(c("base", "eem", "protected"), function(scope) {
  rule <- revision[[scope]]
  data.frame(scope = scope, path = names(rule$original),
    original_md5 = unname(rule$original), current_md5 = unname(rule$current))
}))
write.csv(changes, file.path(directory, "source_revision.csv"), row.names = FALSE)
invisible(check_study())
invisible(eem_guard())
# A changed fingerprint must still fail; the revision is not an unrestricted bypass.
bad <- source_fingerprints()
bad[1] <- "not-an-approved-hash"
stopifnot(inherits(try(verify_source_revision(original$sources, bad, "base"), silent = TRUE), "try-error"))
writeLines("PASS: historical source pins accepted only for this validated revision; unapproved changes rejected.",
  file.path(directory, "SOURCE_VERIFIED"))
cat("Source compatibility checks passed; original manifests are unchanged.\n")
