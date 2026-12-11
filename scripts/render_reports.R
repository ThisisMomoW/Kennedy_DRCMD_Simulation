# Render saved research results only; do not load the simulation runtime.
# Run from the repository root: Rscript --vanilla scripts/render_reports.R [group1|four-method|diagnostics|all]
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) > 1L) stop("Specify one selection: group1, four-method, diagnostics, or all.")
selection <- if (length(arguments)) arguments[[1L]] else "group1"
if (!selection %in% c("group1", "four-method", "diagnostics", "all")) {
  stop("Unknown selection. Use group1, four-method, diagnostics, or all.")
}
if (!file.exists("reports/Group1_DRCMD_Investigation.Rmd")) {
  stop("Run this script from the repository root.")
}
if (dir.exists("library")) .libPaths(unique(c(normalizePath("library"), .libPaths())))
if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("Install rmarkdown before rendering.")
# Respect the TeX installation on PATH; do not silently select a personal TinyTeX
# installation or install missing TeX packages while reproducing a report.
options(tinytex.tlmgr.path = unname(Sys.which("tlmgr")), tinytex.install_packages = FALSE)

reports <- data.frame(
  key = c("group1", "four-method", "score", "training", "upstream", "feasible"),
  input = c("reports/Group1_DRCMD_Investigation.Rmd",
    "reports/Kennedy_DRCMD_Simulation_Report.Rmd",
    "diagnostics/drcmd_score_replacements/report.Rmd",
    "diagnostics/drcmd_training_weights/report.Rmd",
    "diagnostics/drcmd_upstream_oracles/report.Rmd",
    "diagnostics/drcmd_feasible_logistic_g/report.Rmd"),
  filename = c("Group1_DRCMD_Investigation.pdf", "Kennedy_DRCMD_Simulation_Report.pdf",
    "DRCMD_Score_Diagnostics.pdf", "DRCMD_Training_Weights.pdf",
    "DRCMD_Upstream_Oracles.pdf", "DRCMD_Feasible_Logistic_G.pdf"),
  stringsAsFactors = FALSE
)
selected <- if (selection == "all") seq_len(nrow(reports)) else if (selection == "diagnostics") {
  3:6
} else which(reports$key == selection)
for (i in selected) {
  input <- reports$input[[i]]
  output <- if (i <= 2L) "reports" else file.path(dirname(input), "results")
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  message("Rendering ", input)
  rmarkdown::render(input, output_format = "pdf_document",
    output_file = reports$filename[[i]], output_dir = normalizePath(output),
    envir = new.env(parent = globalenv()), quiet = TRUE)
}
