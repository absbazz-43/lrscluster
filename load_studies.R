if (!exists("local_seed", mode = "function")) source("load_lrs.R")
for (.study in c("compare_all.R", "scenario_study.R", "lrs_experiments.R"))
  sys.source(file.path("inst", "benchmarks", .study), envir = environment())
rm(.study)
