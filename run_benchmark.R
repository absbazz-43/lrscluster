# Full simulation from the project root. Run in a fresh session.
# Use view_study.R for instant access to the submitted results instead.
packages <- c("dbscan","cluster","e1071","mclust","kernlab","sparcl")
absent <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(absent)) stop("Please install these packages first: ",paste(absent,collapse=", "))
if(nzchar(Sys.getenv("LRS_IDS")) || nzchar(Sys.getenv("LRS_REPS")))
  stop("Unset LRS_IDS and LRS_REPS to run the full study.")
for(script in c("run","sparse","high_dim","bands","diagnostics")) {
  message("Running ",script)
  source(file.path("study",paste0(script,".R")))
}
run_stability()
run_memory()
source("study/summarize.R")
source("study/check_results.R")
source("study/report.R")
message("Study complete. See study/results and study/LRS_benchmark.pdf.")
