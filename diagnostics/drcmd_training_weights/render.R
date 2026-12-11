# Read saved diagnostic results; rendering performs no estimation.
source("R/load.R")
invisible(check_study())
directory <- "diagnostics/drcmd_training_weights"
output <- normalizePath(file.path(directory, "results"))
stopifnot(file.exists(file.path(output, "VERIFIED")))
for (format in c("pdf_document", "html_document")) {
  extension <- if (format == "pdf_document") "pdf" else "html"
  rmarkdown::render(file.path(directory, "report.Rmd"), output_format = format,
    output_file = paste0("DRCMD_Training_Weights.", extension), output_dir = output,
    envir = new.env(parent = globalenv()), quiet = TRUE)
}
