# Reproduce Figures 1–7 from the supplied matrices and saved statistical results.
run_figures <- function(root) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  runtime <- file.path(root, "pipeline", "runtime")
  figures <- file.path(root, "visualization", paste0("fig", 1:7))
  scripts <- file.path(figures, paste0("Figure", 1:7, ".R"))
  matrices <- file.path(root, "tables", "matrices")
  required <- c(scripts, file.path(figures, "rds"),
                file.path(matrices, c("viruses_filtered.csv", "bacteria_filtered.csv",
                                      "samples.csv", "screening_flow.tsv", "votu_taxonomy_7033.csv")),
                file.path(figures[3], sprintf("Supplementary_Table_%d.tsv", 9:13)))
  if (.Platform$OS.type != "windows") {
    stop("This release uses Windows graphics devices and the Windows Arial and Times New Roman fonts.")
  }
  fonts <- file.path(Sys.getenv("WINDIR"), "Fonts",
                     c("arial.ttf", "times.ttf", "timesbd.ttf", "timesi.ttf"))
  if (!all(file.exists(fonts))) stop("Missing fonts: ", paste(fonts[!file.exists(fonts)], collapse = ", "))
  python <- Sys.getenv("MICROBIOMAP_PYTHON", unname(Sys.which("python")))
  if (!nzchar(python) || !file.exists(python)) {
    stop("Set MICROBIOMAP_PYTHON to the full path to python.exe.")
  }
  python <- normalizePath(python, winslash = "/")
  # Reuse a matching Python installation, or keep the pinned packages in this checkout.
  pins <- file.path(runtime, "requirements.txt")
  check_python <- function(executable) {
    if (!file.exists(executable)) return(FALSE)
    check <- paste0("from importlib.metadata import version, distributions; import sys; ",
                    "installed = {d.name.lower():d.version for d in distributions() if d.name}; ",
                    "pins = [s.strip().split('==') for s in open(sys.argv[1]) if s.strip()]; ",
                    "sys.exit(not all(installed.get(k.lower())==v for k,v in pins))")
    system2(executable, c("-B", "-c", shQuote(check), shQuote(pins))) == 0L
  }
  env_dir <- file.path(root, ".venv")
  local_python <- file.path(env_dir, "Scripts", "python.exe")
  if (!check_python(python)) {
    if (!file.exists(local_python)) {
      status <- system2(python, c("-m", "venv", shQuote(env_dir)))
      if (status != 0L) stop("Could not create the project Python environment.")
    }
    python <- local_python
    if (!check_python(python)) {
      status <- system2(python, c("-m", "pip", "install", "-r", shQuote(pins)))
      if (status != 0L || !check_python(python)) stop("Check the Python versions in requirements.txt.")
    }
  }
  imports <- "import numpy,pandas,scipy,Bio,numba,statsmodels,matplotlib,fitz,reportlab"
  if (system2(python, c("-B", "-c", shQuote(imports))) != 0L) {
    stop("Check pipeline/runtime/requirements.txt.")
  }

  libraries <- .libPaths()
  on.exit(.libPaths(libraries), add = TRUE)
  local_lib <- file.path(root, "renv-library")
  extra_lib <- Sys.getenv("MICROBIOMAP_R_LIB", "E:/tools/figure5-R-4.5")
  .libPaths(c(local_lib, extra_lib, libraries))
  pins_r <- readLines(file.path(runtime, "R-packages.txt"), warn = FALSE)
  specs <- strsplit(pins_r, "@", fixed = TRUE)
  packages <- vapply(specs, "[", "", 1L)
  expected <- vapply(specs, "[", "", 2L)
  unsatisfied <- function() {
    versions <- installed.packages(noCache = TRUE)
    installed <- versions[match(packages, rownames(versions)), "Version"]
    which(is.na(installed) | installed != expected)
  }
  missing <- unsatisfied()
  if (length(missing)) {
    dir.create(local_lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(local_lib, .libPaths()))
    if (!requireNamespace("pak", quietly = TRUE)) {
      install.packages("pak", lib = local_lib, repos = "https://cloud.r-project.org", type = "binary")
    }
    pak::pkg_install(pins_r[missing], lib = local_lib, ask = FALSE, dependencies = NA)
    missing <- unsatisfied()
    if (length(missing)) stop("Required R packages: ", paste(pins_r[missing], collapse = ", "))
  }

  unpack <- file.path(runtime, "unpack.py")
  if (system2(python, c("-B", shQuote(unpack))) != 0L) {
    stop("Check the compressed input files.", call. = FALSE)
  }
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop("Missing project files:\n", paste(missing, collapse = "\n"), call. = FALSE)
  }

  results <- file.path(root, "reproduced")
  script_runner <- file.path(R.home("bin"), "Rscript.exe")
  variables <- c(MICROBIOMAP_ROOT = root, MICROBIOMAP_REDRAW = "1",
                 R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
                 FIGURE4_ROOT = figures[4], FIGURE4_PROJECT_ROOT = "",
                 FIGURE4_SUPPLEMENT_LAYOUT_ONLY = "0",
                 FIGURE4_PYTHON = python, FIGURE5_PYTHON = python,
                 MICROBIOMAP_PYTHON = python, PYTHONDONTWRITEBYTECODE = "1",
                 PYTHONIOENCODING = "utf-8", MPLCONFIGDIR = file.path(tempdir(), "mpl"),
                 LC_ALL = "English_United States.utf8", LANG = "en_US.UTF-8")
  targets <- file.path(results, paste0("fig", 1:7))
  variables <- c(variables, setNames(targets, paste0("FIGURE", 1:7, "_OUTPUT")))
  old <- Sys.getenv(names(variables), unset = NA_character_)
  here <- getwd()
  on.exit({
    setwd(here)
    Sys.unsetenv(names(old)[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  }, add = TRUE)
  do.call(Sys.setenv, as.list(variables))
  setwd(tempdir())

  figure_ids <- list(2:3, 4:15, 16:20, 21:24, 25:28, 29:33, 34)
  table_ids <- list(2, 3:6, 7:13, 14:21, 22:31, 32:39, 40)
  for (i in seq_along(scripts)) {
    target <- targets[i]
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(target)) stop("Cannot write to ", target)
    message("Figure ", i, " of 7")
    status <- system2(script_runner, c("--vanilla", "--encoding=UTF-8", shQuote(scripts[i])))
    if (status != 0L) stop("Figure ", i, " exited with status ", status, call. = FALSE)
    expected <- c(sprintf("Figure%d.pdf", i),
                  sprintf("Supplementary_Figure_%d.pdf", figure_ids[[i]]),
                  sprintf("Supplementary_Table_%d.%s", table_ids[[i]], if (i == 7L) "xlsx" else "tsv"))
    size <- file.size(file.path(target, expected))
    if (anyNA(size) || any(size == 0)) {
      stop("Missing or empty figure outputs: ", paste(expected[is.na(size) | size == 0], collapse = ", "))
    }
  }
  message("Figures 1–7 written to ", results)
  invisible(results)
}

local({
  sources <- unlist(lapply(sys.frames(), function(frame) frame$ofile), use.names = FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  candidates <- c(rev(sources), cli, "Run_Figures.R", "pipeline/Run_Figures.R")
  scripts <- candidates[basename(candidates) == "Run_Figures.R" & file.exists(candidates)]
  if (!length(scripts)) stop("Open pipeline/Run_Figures.R or run it from the project directory.")
  run_figures(dirname(dirname(normalizePath(scripts[1], winslash = "/"))))
})
