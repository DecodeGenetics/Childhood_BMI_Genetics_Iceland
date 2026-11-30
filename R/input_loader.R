# Load analysis objects prepared locally. The private preparation pipeline and
# its data are intentionally not part of this repository.
# Load a prepared RData bundle, check required objects, and load age/YOB constants and reference tables.
load_analysis_input <- function(
  path = Sys.getenv("ANALYSIS_INPUT_FILE", unset = "data/prepared/analysis_input.RData"),
  required = character(),
  envir = .GlobalEnv
) {
  cutoff <- if (exists("YOB_binary_cutoff", envir = envir, inherits = FALSE)) {
    get("YOB_binary_cutoff", envir = envir, inherits = FALSE)
  } else {
    as.numeric(Sys.getenv("YOB_BINARY_CUTOFF", unset = "1975"))
  }
  if (!file.exists(path)) {
    stop("Prepared analysis input file is missing. Set ANALYSIS_INPUT_FILE or place it at data/prepared/analysis_input.RData.", call. = FALSE)
  }
  loaded <- load(path, envir = envir)
  missing <- setdiff(required, loaded)
  if (length(missing)) {
    stop("Prepared analysis input is missing required objects: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  # These analysis constants were originally defined in the upstream
  # transform step. Keep their definitions here so the private preparation
  # pipeline does not need to be distributed with the analysis code.
  age_buckets <- c(paste0(seq(0, 9, by = 3), "months"), "1year", "1_5years", paste0(2:15, "years"))
  assign("YOB_binary_cutoff", cutoff, envir = envir)
  YOB_labels_binary <- c(paste0("Before ", cutoff - 2), paste0(cutoff - 2, " and after"))
  assign("age_buckets", age_buckets, envir = envir)
  assign("YOB_labels_binary", YOB_labels_binary, envir = envir)

  # Public reference tables loaded by the original ELT load step.
  cole_path <- file.path("data", "Cole_2012.txt")
  WHO_boys_path <- file.path("data", "bmi-boys-z-who-2007-exp.xlsx")
  WHO_girls_path <- file.path("data", "bmi-girls-z-who-2007-exp.xlsx")
  reference_paths <- c(cole_path, WHO_boys_path, WHO_girls_path)
  missing_reference <- reference_paths[!file.exists(reference_paths)]
  if (length(missing_reference)) {
    stop("Reference table file(s) missing under data/: ", paste(basename(missing_reference), collapse = ", "), call. = FALSE)
  }
  cole <- tibble::as_tibble(data.table::fread(cole_path))
  WHO_boys <- readxl::read_excel(WHO_boys_path)
  WHO_girls <- readxl::read_excel(WHO_girls_path)
  WHO <- dplyr::bind_rows(list("1" = WHO_boys, "2" = WHO_girls), .id = "SEX")
  WHO$SEX <- as.integer(WHO$SEX)
  assign("cole", cole, envir = envir)
  assign("WHO_boys", WHO_boys, envir = envir)
  assign("WHO_girls", WHO_girls, envir = envir)
  assign("WHO", WHO, envir = envir)
  invisible(loaded)
}
