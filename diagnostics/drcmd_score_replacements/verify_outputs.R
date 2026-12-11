# Run from the project root after rendering. This checks saved outputs only.
source("R/load.R")
source("extensions/drcmd_eem/cli.R")
invisible(check_study())
invisible(eem_guard())

archive <- "maintenance/readability_20261203/original"
for (path in c("results/manifest.rds", "results/drcmd_eem_v1/manifest.rds")) {
  stopifnot(identical(readRDS(path), readRDS(file.path(archive, path))))
}

output <- "diagnostics/drcmd_score_replacements/results"
records <- read.csv(file.path(output, "replicates.csv"))
summary <- read.csv(file.path(output, "summary.csv"))
paired <- read.csv(file.path(output, "paired_mse.csv"))
stopifnot(nrow(records) == 3600, nrow(summary) == 18, nrow(paired) == 15)
stopifnot(length(unique(records$key)) == 600)
stopifnot(!anyDuplicated(records[c("key", "method")]))

for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  attempted <- subset(records, s == row$s & method == row$method)
  finite <- attempted[is.finite(attempted$estimate), ]
  error <- finite$estimate - finite$truth
  count <- length(error)
  rmse <- sqrt(mean(error^2))
  esd <- sd(finite$estimate)
  stopifnot(nrow(attempted) == row$attempted, count == row$finite_n)
  stopifnot(row$failures == nrow(attempted) - count)
  close_numeric(c(row$bias, row$empirical_sd, row$rmse), c(mean(error), esd, rmse))
  close_numeric(c(row$bias_mcse, row$empirical_sd_mcse, row$rmse_mcse),
    c(sd(error) / sqrt(count),
      sd((error - mean(error))^2) / (2 * esd * sqrt(count)),
      sd(error^2) / (2 * rmse * sqrt(count))))
}

for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  baseline <- subset(records, s == row$s & method == "baseline" & finite)
  replacement <- subset(records, s == row$s & method == row$method & finite)
  pairs <- merge(baseline, replacement, by = "key", suffixes = c("_base", "_new"))
  stopifnot(nrow(pairs) == row$paired_n)
  stopifnot(identical(pairs$data_hash_base, pairs$data_hash_new))
  stopifnot(identical(pairs$fold_hash_base, pairs$fold_hash_new))
  difference <- (pairs$estimate_new - pairs$truth_new)^2 -
    (pairs$estimate_base - pairs$truth_base)^2
  close_numeric(c(row$mse_difference, row$mcse),
    c(mean(difference), sd(difference) / sqrt(nrow(pairs))))
}

# Check the values actually printed in the PDF, including every table row.
pdf <- file.path(output, "DRCMD_Score_Diagnostics.pdf")
text_file <- tempfile(fileext = ".txt")
status <- system2("pdftotext", c("-layout", shQuote(pdf), shQuote(text_file)))
stopifnot(status == 0)
pdf_text <- paste(readLines(text_file, warn = FALSE), collapse = " ")
unlink(text_file)
normalize <- function(text) gsub("[[:space:]]+", " ", trimws(text))
pdf_text <- normalize(pdf_text)
labels <- c(baseline = "DRCMD", true_kappa = "True kappa",
  exact_h_fitted = "Exact h (fitted q)", true_kappa_exact_h = "True kappa + exact h",
  all_oracle = "All oracle", kennedy_direct = "Kennedy direct GAM")
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  printed <- sprintf("%d %s %.3f (%.3f) %.3f (%.3f) %.3f (%.3f)",
    row$s, labels[row$method], row$bias, row$bias_mcse,
    row$empirical_sd, row$empirical_sd_mcse, row$rmse, row$rmse_mcse)
  stopifnot(grepl(printed, pdf_text, fixed = TRUE))
}
for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  printed <- sprintf("%d %s %.4g %.4g %.1f%%", row$s, labels[row$method],
    row$mse_difference, row$mcse, 100 * row$fraction_smaller_absolute_error)
  stopifnot(grepl(printed, pdf_text, fixed = TRUE))
}

files <- file.path(output, c("replicates.csv", "summary.csv", "paired_mse.csv",
  "DRCMD_Score_Diagnostics.pdf", "DRCMD_Score_Diagnostics.html", "rmse.pdf", "rmse.png"))
hashes <- tools::md5sum(files)
stopifnot(!anyNA(hashes))
write.csv(data.frame(path = names(hashes), md5 = unname(hashes)),
  file.path(output, "artifact_hashes.csv"), row.names = FALSE)
writeLines(c("PASS: 600 datasets, 3600 records, 18 independently recomputed summary rows, 15 paired rows.",
  "All 33 numerical table rows match the rendered PDF and saved CSVs.",
  "Original manifests unchanged; source guards and protected-output checks passed.",
  paste("Verified:", format(Sys.time(), tz = "UTC"))), file.path(output, "FINAL_VERIFIED"))
cat("Saved results, report tables, manifests and source guards verified.\n")
