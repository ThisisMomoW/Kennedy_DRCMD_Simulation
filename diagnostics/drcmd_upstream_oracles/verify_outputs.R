# Independently verify saved summaries and the rendered report; no estimation.
source("R/load.R")
source("diagnostics/drcmd_upstream_oracles/functions.R")
invisible(check_study())
records <- read.csv(file.path(oracle_output, "replicates.csv"))
summary <- read.csv(file.path(oracle_output, "summary.csv"))
paired <- read.csv(file.path(oracle_output, "paired_mse.csv"))
trace <- read.csv(file.path(oracle_output, "extreme_row_trace.csv"))
old <- read.csv(file.path(weight_output, "replicates.csv"))
oracle <- read.csv("diagnostics/drcmd_score_replacements/results/replicates.csv")
stopifnot(nrow(records) == 2000, nrow(summary) == 10, nrow(paired) == 8)
stopifnot(length(unique(records$key)) == 400, all(table(records$s, records$version) == 200))
for (version in c("C", "oracle")) {
  reference <- if (version == "C") subset(old, version == "C") else subset(oracle, method == "all_oracle")
  current <- records[records$version == version, ]
  matches <- merge(current, reference, by = "key", suffixes = c("_new", "_old"))
  stopifnot(nrow(matches) == 400, identical(matches$data_hash_new, matches$data_hash_old),
    identical(matches$fold_hash_new, matches$fold_hash_old))
  close_numeric(matches$estimate_new, matches$estimate_old)
}
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  x <- records[records$s == row$s & records$version == row$version & records$finite, ]
  error <- x$estimate - x$truth
  stopifnot(length(error) == row$successful, row$outside == sum(abs(x$estimate) > 1),
    row$failures == row$attempted - row$successful)
  close_numeric(c(row$bias, row$empirical_sd, row$rmse, row$bias_mcse, row$rmse_mcse),
    c(mean(error), sd(x$estimate), sqrt(mean(error^2)), sd(error) / sqrt(length(error)),
      sd(error^2) / (2 * sqrt(mean(error^2)) * sqrt(length(error)))))
}
for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  versions <- strsplit(row$comparison, "_minus_", fixed = TRUE)[[1]]
  x <- subset(records, s == row$s & version == versions[1] & finite)
  y <- subset(records, s == row$s & version == versions[2] & finite)
  m <- merge(x, y, by = "key", suffixes = c("_1", "_2"))
  e1 <- m$estimate_1 - m$truth_1
  e2 <- m$estimate_2 - m$truth_2
  change <- e1^2 - e2^2
  baseline <- subset(records, s == row$s & version == "C" & finite)
  worst <- baseline$key[head(order(abs(baseline$estimate - baseline$truth), decreasing = TRUE), 5)]
  top5 <- m$key %in% worst
  stopifnot(length(change) == row$paired_n)
  close_numeric(c(row$mse_difference, row$mcse, row$smaller_error_fraction, row$top5_signed_share),
    c(mean(change), sd(change) / sqrt(length(change)), mean(abs(e1) < abs(e2)),
      sum(change[top5]) / sum(change)))
}
for (key in unique(trace$key)) {
  checkpoint <- readRDS(file.path(oracle_output, "checkpoints", key, "complete.rds"))
  for (version in oracle_versions) {
    p <- checkpoint$predictions[[version]]
    selected <- trace[trace$key == key & trace$version == version, ]
    close_numeric(selected$rd_contribution, p$score[selected$row] / 500)
    close_numeric(mean(p$score), records$estimate[records$key == key & records$version == version])
  }
}
pdf <- file.path(oracle_output, "DRCMD_Upstream_Oracles.pdf")
text_file <- tempfile(fileext = ".txt")
stopifnot(system2("pdftotext", c("-layout", shQuote(pdf), shQuote(text_file))) == 0)
text <- gsub("[[:space:]]+", " ", paste(readLines(text_file, warn = FALSE), collapse = " "))
unlink(text_file)
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  label <- if (row$version == "oracle") "All oracle" else row$version
  expected <- sprintf("%d %s %.3f %.3f %.3f %d %d %d", row$s, label,
    row$bias, row$empirical_sd, row$rmse, row$outside, row$failures, row$successful)
  stopifnot(grepl(expected, text, fixed = TRUE))
}
files <- list.files(oracle_output, pattern = "\\.(csv|pdf|html)$", full.names = TRUE)
files <- files[!grepl("artifact_hashes.csv$", files)]
hashes <- tools::md5sum(files)
write.csv(data.frame(path = names(hashes), md5 = unname(hashes)),
  file.path(oracle_output, "artifact_hashes.csv"), row.names = FALSE)
writeLines(c("PASS: 400 datasets; 1600 primary records plus 400 matching all-oracle values.",
  "C estimates unchanged; numerical summaries, paired MCSEs, top-five attribution and row traces verified.",
  "Rendered performance table agrees with CSVs.",
  paste("Verified:", format(Sys.time(), tz = "UTC"))), file.path(oracle_output, "FINAL_VERIFIED"))
cat("All output checks passed.\n")
