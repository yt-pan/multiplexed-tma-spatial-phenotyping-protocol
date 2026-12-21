#!/usr/bin/env Rscript

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop(paste("Unexpected argument:", key))
    }
    name <- substring(key, 3)
    if (i == length(args) || startsWith(args[[i + 1]], "--")) {
      out[[name]] <- TRUE
      i <- i + 1
    } else {
      out[[name]] <- args[[i + 1]]
      i <- i + 2
    }
  }
  out
}

need_arg <- function(args, name) {
  value <- args[[name]]
  if (is.null(value)) {
    stop(paste("Missing required argument --", name, sep = ""))
  }
  value
}

args <- parse_args()
input_table <- need_arg(args, "input_table")
signature_matrix <- need_arg(args, "signature_matrix")
output_dir <- need_arg(args, "output_dir")
input_table <- normalizePath(input_table, mustWork = TRUE)
signature_matrix <- normalizePath(signature_matrix, mustWork = TRUE)
output_dir <- normalizePath(output_dir, mustWork = FALSE)
project_title <- ifelse(is.null(args[["project_title"]]), "celesta_run", args[["project_title"]])
max_iteration <- as.integer(ifelse(is.null(args[["max_iteration"]]), "10", args[["max_iteration"]]))
cell_change_threshold <- as.numeric(ifelse(is.null(args[["cell_change_threshold"]]), "0.01", args[["cell_change_threshold"]]))
run_filter <- !is.null(args[["run_filter"]])
high_marker_threshold <- as.numeric(ifelse(is.null(args[["high_marker_threshold"]]), "0.9", args[["high_marker_threshold"]]))
low_marker_threshold <- as.numeric(ifelse(is.null(args[["low_marker_threshold"]]), "0.4", args[["low_marker_threshold"]]))
make_plots <- !is.null(args[["make_plots"]])

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

suppressPackageStartupMessages({
  library(CELESTA)
  library(Rmixmod)
  library(spdep)
  library(ggplot2)
  library(reshape2)
  library(zeallot)
})

prior_marker_info <- read.csv(signature_matrix, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
if (any(rowSums(!is.na(prior_marker_info[, -(1:2), drop = FALSE])) == 0)) {
  stop("Each signature must specify at least one marker. CELESTA assigns Unknown automatically.")
}
imaging_data <- read.csv(input_table, row.names = 1, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

# R set.seed alone does not control Rmixmod's C++ initialisation.
# Use private closures in this process. Never patch installed namespaces.
seed <- if (is.null(args[["seed"]])) 17L else as.integer(args[["seed"]])
if (!is.finite(seed) || seed <= 0 || seed > 2147483640) stop("Invalid positive seed")
set.seed(seed)
if (!identical(names(imaging_data), c("Y","X",names(prior_marker_info)[-(1:2)])) ||
    !all(is.finite(as.matrix(imaging_data))) || anyDuplicated(rownames(imaging_data))) {
    stop("Require unique IDs, finite Y, X and markers in signature order")
}
if (nrow(imaging_data)<=5L || any(vapply(imaging_data[-(1:2)], function(x) length(unique(x))<2, logical(1)))) {
    stop("Require more than five objects and nonconstant markers for CELESTA")
}
ns <- asNamespace("CELESTA")
local_fit <- new.env(parent=ns)
for (fn in c("CreateCelestaObject","CalcMarkerActivationProbability","BuildSigmoidFunction","FitGmmModel")) {
    f <- get(fn,envir=ns,inherits=FALSE)
    environment(f) <- local_fit
    assign(fn,f,envir=local_fit)
}
fit_seeds <- integer()
local_fit$mixmodCluster <- function(...) {
    for (i in seq.int(seed,seed+4L)) {
        result <- Rmixmod::mixmodCluster(..., seed=i)
        if (!result@error && length(result@results)>0L) {
            fit_seeds <<- c(fit_seeds,i)
            return(result)
        }
        message("GMM fit failed with seed ",i)
    }
    stop("No fitted mixture with the five fixed initializations. Inspect marker distribution and zeros.")
}
celesta_obj <- local_fit$CreateCelestaObject(project_title = project_title, prior_marker_info, imaging_data)
if (length(fit_seeds)!=ncol(imaging_data)-2L) stop("Unexpected CELESTA fitting path. Check the pinned commit.")
write.csv(data.frame(marker=names(imaging_data)[-(1:2)],seed=fit_seeds),"gmm_seeds.csv",row.names=FALSE)
if (run_filter) {
  celesta_obj <- FilterCells(
    celesta_obj,
    high_marker_threshold = high_marker_threshold,
    low_marker_threshold = low_marker_threshold
  )
}
celesta_obj <- AssignCells(
  celesta_obj,
  max_iteration = max_iteration,
  cell_change_threshold = cell_change_threshold
)

final_cell_type_assignment <- celesta_obj@final_cell_type_assignment
final_cell_type_assignment <- cbind(cell_id = rownames(imaging_data), final_cell_type_assignment)
assignment_path <- file.path(output_dir, paste0(project_title, "_CELESTA_assigned_cell_types.csv"))
write.csv(final_cell_type_assignment, file = assignment_path, row.names = FALSE)
generic_assignment_path <- file.path(output_dir, "celesta_cell_assignments.csv")
write.csv(final_cell_type_assignment, file = generic_assignment_path, row.names = FALSE)

if (make_plots) {
  try({
    png(file.path(output_dir, "plot_cell_assignment.png"), width = 1800, height = 1600, res = 200)
    PlotCellsAnyCombination(
      cell_type_assignment_to_plot = celesta_obj@final_cell_type_assignment[, (celesta_obj@total_rounds + 1)],
      coords = celesta_obj@coords,
      prior_info = prior_marker_info,
      cell_number_to_use = unique(c(0, seq_len(min(10, nrow(prior_marker_info))))),
      test_size = 1
    )
    dev.off()
  }, silent = TRUE)
  try({
    PlotExpProb(
      coords = celesta_obj@coords,
      marker_exp_prob = celesta_obj@marker_exp_prob,
      prior_marker_info = prior_marker_info,
      save_plot = TRUE
    )
  }, silent = TRUE)
}

summary <- data.frame(
  project_title = project_title,
  input_table = normalizePath(input_table),
  signature_matrix = normalizePath(signature_matrix),
  cells_input = nrow(imaging_data),
  markers_input = ncol(imaging_data)-2L,
  seed = seed,
  run_filter = run_filter,
  max_iteration = max_iteration,
  cell_change_threshold = cell_change_threshold,
  assignment_path = assignment_path,
  generic_assignment_path = generic_assignment_path,
  stringsAsFactors = FALSE
)
write.csv(summary, file = file.path(output_dir, "step10_celesta_summary.csv"), row.names = FALSE)
message("CELESTA assignment written to: ", assignment_path)
