#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- normalizePath(sub(file_arg, "", args[startsWith(args, file_arg)][1]), mustWork = TRUE)
step_dir <- dirname(script_path)
python_script <- file.path(step_dir, "scripts", "prepare_celesta_input.py")

python_bin <- Sys.getenv("PYTHON_BIN", "python")
user_args <- commandArgs(trailingOnly = TRUE)
status <- system2(python_bin, c(python_script, user_args))
if (!identical(status, 0L)) {
  quit(status = status)
}
