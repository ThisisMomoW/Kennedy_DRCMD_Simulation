# Independent recomputation from saved estimates; no model fitting.
source("R/load.R")
source("diagnostics/drcmd_training_weights/functions.R")
invisible(check_study())
records <- read.csv(file.path(weight_output, "replicates.csv"))
summary <- read.csv(file.path(weight_output, "summary.csv"))
paired <- read.csv(file.path(weight_output, "paired_mse.csv"))
predictions <- read.csv(file.path(weight_output, "held_out_predictions.csv"))
propensity <- read.csv(file.path(weight_output, "propensity.csv"))
example <- read.csv(file.path(weight_output, "row_272.csv"))
previous <- read.csv("diagnostics/drcmd_score_replacements/results/replicates.csv")
stopifnot(nrow(records) == 1600, nrow(summary) == 8, nrow(paired) == 6)
stopifnot(length(unique(records$key)) == 400)
for (version in c("A", "B")) {
  current <- records[records$version == version, ]
  old_method <- if (version == "A") "baseline" else "true_kappa"
  old <- previous[previous$method == old_method & previous$key %in% current$key, ]
  matched <- merge(current, old, by = "key", suffixes = c("_new", "_old"))
  stopifnot(nrow(matched) == 400)
  close_numeric(matched$estimate_new, matched$estimate_old)
  stopifnot(identical(matched$data_hash_new, matched$data_hash_old),
    identical(matched$fold_hash_new, matched$fold_hash_old))
}
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  finite <- records[records$s == row$s & records$version == row$version & records$finite, ]
  error <- finite$estimate - finite$truth
  stopifnot(nrow(finite) == row$finite_n, row$failures == 200 - nrow(finite))
  close_numeric(c(row$bias, row$empirical_sd, row$rmse),
    c(mean(error), sd(finite$estimate), sqrt(mean(error^2))))
  p <- predictions[predictions$s == row$s & predictions$version == row$version &
    predictions$key %in% finite$key, ]
  eligible <- p$true_g >= .4 & p$true_g <= .6 & is.finite(p$g)
  boundary <- sum(p$g[eligible] <= .01 | p$g[eligible] >= .99)
  saved <- propensity[propensity$s == row$s & propensity$version == row$version, ]
  stopifnot(saved$boundary_n == boundary, saved$denominator == sum(eligible))
}
for (i in seq_len(nrow(paired))) {
  row <- paired[i, ]
  versions <- strsplit(row$comparison, "_minus_", fixed = TRUE)[[1]]
  first <- subset(records, s == row$s & version == versions[1] & finite)
  second <- subset(records, s == row$s & version == versions[2] & finite)
  matched <- merge(first, second, by = "key", suffixes = c("_first", "_second"))
  d <- (matched$estimate_first - matched$truth_first)^2 -
    (matched$estimate_second - matched$truth_second)^2
  stopifnot(length(d) == row$paired_n)
  close_numeric(c(row$mse_difference, row$mcse), c(mean(d), sd(d) / sqrt(length(d))))
  original <- subset(records, s == row$s & version == "A" & finite)
  worst <- original$key[head(order((original$estimate - original$truth)^2, decreasing = TRUE), 5)]
  is_worst <- matched$key %in% worst
  close_numeric(row$top5_signed_share, sum(d[is_worst]) / sum(d))
}
for (version in c("A", "B", "C", "D")) {
  p <- predictions[predictions$key == "e05_r0087" & predictions$version == version & predictions$row == 272, ]
  e <- example[example$version == version, ]
  close_numeric(c(e$fitted_g1, e$fitted_m1, e$q1, e$fitted_h1, e$final_kappa, e$row_rd_contribution),
    c(p$g, p$m1, p$q1, p$h1, p$kappa, p$score / 500))
}

pdf <- file.path(weight_output, "DRCMD_Training_Weights.pdf")
text_file <- tempfile(fileext = ".txt")
stopifnot(system2("pdftotext", c("-layout", shQuote(pdf), shQuote(text_file))) == 0)
text <- gsub("[[:space:]]+", " ", paste(readLines(text_file, warn = FALSE), collapse = " "))
unlink(text_file)
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  printed <- sprintf("%d %s %d/%d %.3f (%.3f) %.3f %.3f (%.3f)",
    row$s, row$version, row$finite_n, row$attempted, row$bias, row$bias_mcse,
    row$empirical_sd, row$rmse, row$rmse_mcse)
  stopifnot(grepl(printed, text, fixed = TRUE))
}
for (i in seq_len(nrow(example))) {
  row <- example[i, ]
  printed <- sprintf("%s %.3f %.3f %.3f %.3f %.4f %.3f %.3f", row$version,
    row$fitted_g1, row$fitted_m1, row$q1, row$fitted_h1, row$final_kappa,
    row$row_rd_contribution, row$replicate_estimate)
  stopifnot(grepl(printed, text, fixed = TRUE))
}
files <- list.files(weight_output, pattern = "\\.(csv|pdf|html)$", full.names = TRUE)
files <- files[!grepl("artifact_hashes.csv$", files)]
hashes <- tools::md5sum(files)
write.csv(data.frame(path = names(hashes), md5 = unname(hashes)),
  file.path(weight_output, "artifact_hashes.csv"), row.names = FALSE)
writeLines(c("PASS: 400 original datasets; 1600 version records; A/B match prior diagnostic.",
  "Summary, propensity boundary counts, paired MSE changes and row-272 scores independently verified.",
  "PDF performance and row-272 tables checked against CSVs.",
  paste("Verified:", format(Sys.time(), tz = "UTC"))), file.path(weight_output, "FINAL_VERIFIED"))
cat("All output checks passed.\n")
