#!/usr/bin/env Rscript

parse_args <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) {
      stop("Unexpected argument: ", key)
    }
    name <- substring(key, 3)
    if (i == length(argv) || startsWith(argv[[i + 1]], "--")) {
      out[[name]] <- TRUE
      i <- i + 1
    } else {
      out[[name]] <- argv[[i + 1]]
      i <- i + 2
    }
  }
  out
}

need_arg <- function(args, name) {
  value <- args[[name]]
  if (is.null(value)) {
    stop("Missing required argument --", name)
  }
  value
}

pick_first <- function(cols, candidates) {
  hit <- candidates[candidates %in% cols]
  if (length(hit) == 0) {
    NA_character_
  } else {
    hit[[1]]
  }
}

args <- parse_args()
assignment_csv <- normalizePath(need_arg(args, "cell_assignment_csv"), mustWork = TRUE)
singlecell_csv <- normalizePath(need_arg(args, "singlecell_csv"), mustWork = TRUE)
metadata_csv <- args[["metadata_csv"]]
output_dir <- normalizePath(need_arg(args, "output_dir"), mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

assignments <- read.csv(assignment_csv, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
features <- read.csv(singlecell_csv, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")

assignment_cell_id <- if (!is.null(args[["assignment_cell_id_col"]])) args[["assignment_cell_id_col"]] else pick_first(names(assignments), c("cell_id", "unique_cell_id", "CellID"))
feature_cell_id <- if (!is.null(args[["feature_cell_id_col"]])) args[["feature_cell_id_col"]] else pick_first(names(features), c("unique_cell_id", "cell_id", "CellID"))
if (is.na(assignment_cell_id) || !(assignment_cell_id %in% names(assignments))) {
  stop("Could not identify a cell identifier column in the CELESTA assignment table.")
}
if (is.na(feature_cell_id) || !(feature_cell_id %in% names(features))) {
  stop("Could not identify a cell identifier column in the single-cell feature table.")
}

phenotype_col <- args[["phenotype_col"]]
if (is.null(phenotype_col)) {
  candidates <- c("Final cell type", "final_cell_type", "final_cell_type_assignment", "cell_type", "Celltype", "phenotype")
  phenotype_col <- pick_first(names(assignments), candidates)
  if (is.na(phenotype_col)) {
    stop("Specify --phenotype_col")
  }
}
if (!(phenotype_col %in% names(assignments))) {
  stop("Phenotype column not found in assignment table: ", phenotype_col)
}

x_col <- if (!is.null(args[["x_col"]])) args[["x_col"]] else pick_first(names(features), c("X", "x", "centroid_x", "global_x"))
y_col <- if (!is.null(args[["y_col"]])) args[["y_col"]] else pick_first(names(features), c("Y", "y", "centroid_y", "global_y"))
if (is.na(x_col) || is.na(y_col)) {
  stop("Could not identify x/y coordinate columns in the single-cell feature table.")
}

image_col <- if (!is.null(args[["image_col"]])) args[["image_col"]] else pick_first(names(features), c("ImageID", "image_id", "unique_core_id", "core_id", "slide_id"))

assignments[[".CellID"]] <- as.character(assignments[[assignment_cell_id]])
features[[".CellID"]] <- as.character(features[[feature_cell_id]])
if (anyNA(features$.CellID) || anyNA(assignments$.CellID) ||
    any(!nzchar(trimws(features$.CellID))) || any(!nzchar(trimws(assignments$.CellID))) ||
    anyDuplicated(features$.CellID) || anyDuplicated(assignments$.CellID) ||
    !setequal(features$.CellID, assignments$.CellID)) stop("Require identical, unique, complete cell ID sets")
if (is.na(image_col) || !(image_col %in% names(features))) stop("Supply an image identifier column")
merged <- merge(
  features,
  assignments[, c(".CellID", phenotype_col), drop = FALSE],
  by = ".CellID",
  all.x = FALSE,
  all.y = FALSE
)
if (nrow(merged) == 0) {
  stop("No matching cells between CELESTA assignments and single-cell feature table.")
}

image_id <- if (!is.na(image_col) && image_col %in% names(merged)) as.character(merged[[image_col]]) else rep("example_image", nrow(merged))
scope <- data.frame(
  ImageID = image_id,
  CellID = merged[[".CellID"]],
  Celltype = as.character(merged[[phenotype_col]]),
  X = as.numeric(merged[[x_col]]),
  Y = as.numeric(merged[[y_col]]),
  stringsAsFactors = FALSE
)
if (anyNA(scope) || any(!is.finite(scope$X)) || any(!is.finite(scope$Y)) ||
    any(!nzchar(trimws(scope$ImageID))) || any(!nzchar(trimws(scope$Celltype))) ||
    nrow(scope) != nrow(features)) stop("Incomplete spatial export")

write.csv(scope, file.path(output_dir, "scope_input.csv"), row.names = FALSE)
write.csv(merged, file.path(output_dir, "scope_input_with_metadata.csv"), row.names = FALSE)

if (!is.null(metadata_csv) && file.exists(metadata_csv)) {
  file.copy(metadata_csv, file.path(output_dir, "sample_metadata.csv"), overwrite = TRUE)
}

summary_lines <- c(
  "{",
  paste0('  "cell_assignment_csv": "', gsub("\\\\", "/", assignment_csv), '",'),
  paste0('  "singlecell_csv": "', gsub("\\\\", "/", singlecell_csv), '",'),
  paste0('  "cells_written": ', nrow(scope), ","),
  paste0('  "assignment_cell_id_col": "', assignment_cell_id, '",'),
  paste0('  "feature_cell_id_col": "', feature_cell_id, '",'),
  paste0('  "phenotype_col": "', phenotype_col, '",'),
  paste0('  "x_col": "', x_col, '",'),
  paste0('  "y_col": "', y_col, '",'),
  paste0('  "image_col": "', ifelse(is.na(image_col), "", image_col), '"'),
  "}"
)
writeLines(summary_lines, file.path(output_dir, "step11_prepare_scope_summary.json"))
message("SCOPE-compatible input written to: ", file.path(output_dir, "scope_input.csv"))
