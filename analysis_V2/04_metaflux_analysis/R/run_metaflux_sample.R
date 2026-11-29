## run_metaflux_sample.R - one METAFlux community model for one sample (Slurm array task)
##   Rscript R/run_metaflux_sample.R <run_dir> <task index | sample name> [n_bootstrap override]
## run_dir = workdir/analysis_V2/metaflux/<mode> written by chapter 01 (inputs/<sample>/, samples.csv, run_params.json)
args <- commandArgs(trailingOnly = TRUE)
renv::load(normalizePath("."))                     # book renv (cwd = 04_metaflux_analysis)
source("R/metaflux_tools.R")
run_dir <- args[1]; key <- args[2]
p <- jsonlite::read_json(file.path(run_dir, "run_params.json"))
s <- read.csv(file.path(run_dir, "samples.csv"))
sample <- if (grepl("^[0-9]+$", key)) s$sample[as.integer(key)] else key
nb <- if (length(args) >= 3) as.integer(args[3]) else p$n_bootstrap
out <- file.path(run_dir, if (length(args) >= 3) "smoke" else "samples", sample)
if (file.exists(file.path(out, "run_info.json")) && length(args) < 3) { cat("done already:", sample, "\n"); quit(save = "no") }
run_sample(sample, file.path(run_dir, "inputs", sample), out, medium = p$medium, n_boot = nb, seed = p$seed)
