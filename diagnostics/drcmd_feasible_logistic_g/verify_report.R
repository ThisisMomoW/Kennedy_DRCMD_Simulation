source("R/load.R")
source("diagnostics/drcmd_feasible_logistic_g/functions.R")
source("extensions/drcmd_eem/runtime.R")
invisible(check_study())
invisible(eem_guard())
output <- feasible_output
pdf <- file.path(output, "DRCMD_Feasible_Logistic_G.pdf")
html <- file.path(output, "DRCMD_Feasible_Logistic_G.html")
stopifnot(file.exists(pdf), file.exists(html), file.info(pdf)$size > 10000)
text_path <- file.path(output, "report_text.txt")
status <- system2("pdftotext", c("-layout", shQuote(pdf), shQuote(text_path)))
stopifnot(status == 0)
text <- paste(readLines(text_path), collapse = " ")
summary <- read.csv(file.path(output, "summary.csv"))
paired <- read.csv(file.path(output, "paired_mse.csv"))
traces <- read.csv(file.path(output, "row_traces.csv"))
expected <- c(sprintf("%.3f", unlist(summary[c("bias", "empirical_sd", "rmse")])),
  sprintf("%.4f", paired$mse_difference), sprintf("%.4f", paired$mcse),
  sprintf("%.3f", traces$row_rd_contribution), sprintf("%.3f", traces$estimate),
  "629 / 75517", "160 / 75517", "126/200", "118/200", "e05_r0013", "e05_r0195")
stopifnot(all(vapply(expected, function(x) grepl(x, text, fixed = TRUE), TRUE)))
accounting <- read.table(file.path(output, "slurm_accounting.txt"), sep = "|", fill = TRUE,
  col.names = c("job", "state", "exit", "elapsed", "cpu", "empty"))
tasks <- accounting[!grepl("\\.", accounting$job), ]
stopifnot(nrow(tasks) == 40, all(tasks$state == "COMPLETED"), all(tasks$exit == "0:0"))
code <- list.files(feasible_directory, pattern = "\\.(R|Rmd|sh)$", full.names = TRUE)
hash <- tools::md5sum(code)
write.csv(data.frame(path = names(hash), md5 = unname(hash)),
  file.path(output, "diagnostic_source_hashes.csv"), row.names = FALSE)
writeLines(c("PASS: 400 paired original datasets; no source/checkpoint changes to the original study.",
  "All 40 Slurm array tasks completed with exit 0:0; no execution timeouts.",
  "Baseline replay error zero; native package, weights, prediction provenance and splits verified.",
  "Six summary rows and paired CSVs verified against replicate-level results.",
  "PDF numbers and requested row traces verified against CSVs; HTML also rendered.",
  "Nine nonconverged logistic subfits in two replicates retained with finite estimates.",
  "Existing three/four-method study source and protected result guards passed; changes remain local."),
  file.path(output, "FINAL_VERIFIED"))
cat("Report, scheduler and original-study preservation checks passed.\n")
