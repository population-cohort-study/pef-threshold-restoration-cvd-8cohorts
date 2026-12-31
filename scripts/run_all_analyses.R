# Launch the five stages with independent R sessions and a common working directory.
Sys.setenv(LC_COLLATE = "C", OMP_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
if (Sys.setlocale("LC_COLLATE", "C") != "C") stop("Cannot set C collation.")

arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(arg) != 1L) stop("Use Rscript --vanilla scripts/run_all_analyses.R")
entry <- normalizePath(sub("^--file=", "", arg), mustWork = TRUE)
setwd(dirname(dirname(entry)))
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
stages <- file.path("scripts", c(
  "01_clean_harmonize_8cohorts.R",
  "02_primary_positive_verification.R",
  "03_audit_clean_and_results.R",
  "04_render_ejpc_figures.R",
  "05_verify_ejpc_figures.R"
))
if (!file.exists(rscript) || !all(file.exists(stages))) stop("Incomplete R or script installation.")
if (getRversion() != "4.5.1") warning("The reference analysis used R 4.5.1.")

packages <- c("data.table", "survival", "mice", "metafor", "lme4", "splines",
              "digest", "jsonlite", "grid", "ragg", "systemfonts", "jpeg", "pdftools")
missing_pkgs <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Install the missing R packages: ", paste(missing_pkgs, collapse = ", "))
if (!nzchar(Sys.which("qpdf"))) stop("Add the qpdf executable to PATH.")
if (!capabilities("cairo") || !"Arial" %in% systemfonts::system_fonts()$family) {
  stop("Rendering requires Cairo and the Arial font family.")
}
poppler <- pdftools::poppler_config()
if (!isTRUE(poppler$can_render) || !isTRUE(poppler$has_pdf_data)) {
  stop("Use a Poppler build with PDF rendering and text extraction.")
}

# Stop before writing outputs if the private inputs have not been assembled.
folders <- c("CHARLS", "CHARLS_supp", "CHARLS_supp2", "ELSA", "ELSA_supp",
             "HRS", "HRS_supp", "SHARE", "UKHLS", "UKHLS_supp", "UKHLS_supp2",
             "UKHLS_supp3", "UKHLS_supp4", "NHANES", "NHANES_supp",
             "NHANES_supp2", "KNHANES", "LASI")
if (!all(dir.exists(file.path("data_raw", folders))) ||
    length(list.files("website_originals", pattern = "[.]zip$", ignore.case = TRUE)) != 18L) {
  stop("Prepare the authorised extracts and 18 source archives as described in docs/Cohort_Public_Codebook_Mapping.md.")
}

for (i in seq_along(stages)) {
  message(sprintf("[%d/%d] Starting %s", i, length(stages), basename(stages[i])))
  status <- system2(rscript, c("--vanilla", shQuote(stages[i])))
  if (status != 0L) {
    message(sprintf("Stopped at %s (exit %d).", basename(stages[i]), status))
    quit(save = "no", status = status, runLast = FALSE)
  }
  message(sprintf("[%d/%d] Completed %s", i, length(stages), basename(stages[i])))
}
message("All five stages completed successfully.")
