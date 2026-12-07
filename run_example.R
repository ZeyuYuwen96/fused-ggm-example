#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1L || (length(args)==1L && !(args[1L] %in% c("--run","--recompute"))))
  stop("Usage: Rscript run_example.R [--run|--recompute]")
recompute <- length(args)==1L && args[1L]=="--recompute"
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
root <- dirname(normalizePath(script))
show_results <- function(folder) {
  cat("Selected multipliers:\n")
  print(read.csv(file.path(folder,"selected_tuning.csv")),row.names=FALSE)
  cat("\nResults:\n")
  print(read.csv(file.path(folder,"full_testing_summary.csv")),row.names=FALSE)
  cat("\nSaved in",folder,"\n")
}
if (!length(args)) {
  show_results(file.path(root,"example_results"))
  quit(save="no",status=0L)
}
out <- file.path(root,"results")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
run_stage <- function(stage,...) {
  cat("Running",stage,paste(c(...),collapse=" "),"\n")
  status <- system2(file.path(R.home("bin"),"Rscript"),
                    shQuote(c(file.path(root,"pipeline.R"),stage,...)))
  if (!identical(status,0L)) stop("Stage failed: ",stage)
}
missing_or_force <- function(paths) recompute || !all(file.exists(paths))
data_paths <- file.path(out,c("alternative_seed_2027101101.rds",
                              "null_seed_2027101201.rds"))
if (missing_or_force(data_paths)) run_stage("generate","1")
if (missing_or_force(file.path(out,"selected_lambda.csv"))) run_stage("lambda")
for (id in seq_len(10L)) {
  paths <- file.path(out,sprintf("stars_%02d_gamma_%02d.rds",id,c(30,40,50)))
  if (missing_or_force(paths)) run_stage("stars-fit",as.character(id))
}
if (missing_or_force(file.path(out,"selected_tuning.csv"))) run_stage("stars-summary")
for (experiment in c("alternative","null")) {
  path <- file.path(out,sprintf("test_%s_rep_001_metrics.csv",experiment))
  if (missing_or_force(path)) run_stage("test",experiment,"1")
}
if (missing_or_force(file.path(out,c("summary.csv","full_testing_summary.csv"))))
  run_stage("summary")
show_results(out)
