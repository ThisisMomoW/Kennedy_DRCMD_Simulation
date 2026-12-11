# Render saved diagnostic results only; no simulation or estimation is launched.
source("R/load.R")
invisible(check_study())
input <- "diagnostics/drcmd_score_replacements/report.Rmd"
output <- normalizePath("diagnostics/drcmd_score_replacements/results")
stopifnot(file.exists(file.path(output, "VERIFIED")))
for (format in c("pdf_document", "html_document")) {
  extension <- if (format == "pdf_document") "pdf" else "html"
  rmarkdown::render(input, output_format = format,
    output_file = paste0("DRCMD_Score_Diagnostics.", extension), output_dir = output,
    envir = new.env(parent = globalenv()), quiet = TRUE)
}
