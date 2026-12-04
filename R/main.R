# Command-line entry point for ASDComm network inference and manuscript analyses.

# Order matches the manuscript results and the figure assembly input directories.
ANALYSIS_NAMES <- c(
  "network_score_distribution",
  "regional_network_comparison",
  "differential_communication",
  "regulatory_cascades",
  "method_comparison"
)

script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L)
    stop("Run this script with Rscript.")
  normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
}

thesis_config <- function(code_dir) {
  workspace <- normalizePath(Sys.getenv("ASD_PROJECT_ROOT", unset = code_dir), winslash = "/",
    mustWork = TRUE)
  output_dir <- Sys.getenv("ASD_OUTPUT_DIR", unset = file.path(code_dir, "reproduced"))
  list(code_dir = code_dir, workspace = workspace, output_dir = output_dir)
}

run_analysis <- function(name, config, figures = FALSE) {
  filename <- file.path(config$code_dir, "R", "analysis", paste0(name, ".R"))
  module <- new.env(parent = environment(run_analysis))
  if (figures) {
    source(file.path(config$code_dir, "R", "plotting.R"), local = module, encoding = "UTF-8")
  }
  source(filename, local = module, encoding = "UTF-8")
  index <- match(name, ANALYSIS_NAMES)
  out <- file.path(config$output_dir, sprintf("result%d", index))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  message("Running ", name, ": ", out)
  module$run(config$workspace, out, figures)
  invisible(out)
}

thesis_main <- function(forced_analysis = NULL, code_dir = dirname(dirname(script_path()))) {
  if (.Platform$OS.type == "windows") {
    invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
  }
  args <- commandArgs(TRUE)
  if (any(args %in% c("--help", "-h"))) {
    cat(
      "Rscript --vanilla R/main.R [all|analysis-name|1–5] [--figures]\n",
      "Rscript --vanilla R/main.R build-network <dataset>\n\n",
      "Analysis names:\n",
      paste0("  ", seq_along(ANALYSIS_NAMES), ". ", ANALYSIS_NAMES, "\n", collapse = ""),
      sep = ""
    )
    return(invisible(NULL))
  }
  figures <- "--figures" %in% args
  mode <- setdiff(args, "--figures")
  config <- thesis_config(code_dir)
  if (length(mode) && identical(mode[1L], "build-network")) {
    if (!is.null(forced_analysis) || length(mode) != 2L || figures) {
      stop("Network build usage: Rscript --vanilla R/main.R build-network ASD_ACC")
    }
    expression_root <- normalizePath(Sys.getenv("ASD_EXPRESSION_ROOT", unset = config$workspace),
      winslash = "/", mustWork = TRUE)
    default_lr <- file.path(config$workspace, "outputs/ACC_result3_revised_20261022", "databases/01_Ligand_receptor/LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv")
    lr_db <- Sys.getenv("ASD_LR_DB", unset = default_lr)
    source(file.path(config$code_dir, "R", "network.R"), local = TRUE, encoding = "UTF-8")
    return(invisible(build_network(mode[2L], expression_root, lr_db, config$output_dir)))
  }
  numeric_modes <- as.character(seq_along(ANALYSIS_NAMES))
  valid_modes <- c("all", ANALYSIS_NAMES, numeric_modes)
  if (length(mode) > 1L || (length(mode) && !mode %in% valid_modes)) {
    stop("Select all, an analysis name, or a number from 1 to 5. See --help.")
  }
  if (!is.null(forced_analysis) && length(mode)) {
    stop("A standalone analysis script accepts only --figures.")
  }
  selected <- ANALYSIS_NAMES
  if (!is.null(forced_analysis)) {
    selected <- forced_analysis
  } else if (length(mode) && mode != "all") {
    selected <- if (mode %in% numeric_modes) ANALYSIS_NAMES[as.integer(mode)] else mode
  }

  for (name in selected) run_analysis(name, config, figures)
  invisible(NULL)
}

if (sys.nframe() == 0L) thesis_main()
