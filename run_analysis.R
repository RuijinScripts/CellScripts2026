PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
source(file.path(PROJECT_ROOT, "R", "00_config.R"), chdir = TRUE)

analysis_scripts <- c(
  "01_overall_scRNA_FigS3.R",
  "02_B_cell_Fig5_S3_S4.R",
  "03_BCR_clone_Fig5_S4.R",
  "04_T_cell_Fig6_S3_S4_S5.R",
  "05_TCR_clone_Fig6_S5.R",
  "06_GSVA_FigS6.R",
  "07_module_scores_FigS6.R",
  "08_cellchat_FigS6.R"
)

for (script in analysis_scripts) {
  message("Running ", script)
  source(file.path(PROJECT_ROOT, "R", script), chdir = TRUE)
}

writeLines(capture.output(sessionInfo()), file.path(RESULTS_DIR, "sessionInfo.txt"))
message("Done")
