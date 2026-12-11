source("R/load.R")
invisible(check_study())
directory <- "diagnostics/drcmd_feasible_logistic_g"
output <- normalizePath(file.path(directory, "results"))
stopifnot(file.exists(file.path(output, "OUTPUTS_VERIFIED")))
for (format in c("pdf_document", "html_document")) {
  extension <- if (format == "pdf_document") "pdf" else "html"
  rmarkdown::render(file.path(directory, "report.Rmd"), output_format = format,
    output_file = paste0("DRCMD_Feasible_Logistic_G.", extension), output_dir = output,
    envir = new.env(parent = globalenv()), quiet = TRUE)
}
