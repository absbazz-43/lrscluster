# Read completed results without fitting any models.
read_result <- function(name) read.csv(file.path("study","results",paste0(name,".csv")),na.strings=c("","NA"))
scores <- read_result("by_condition")
grid_means <- read_result("primary_means")
comparisons <- read_result("paired_test_ARI")
conditions <- read_result("design")
fit_log <- read_result("fits")
stability_scores <- read_result("stability")
band_check <- read_result("band_sensitivity")
memory_profile <- read_result("memory")
show_scores <- function(experiment="geometry", metric="test_ARI",
                        methods=c("LRS","LRS_margin","KMpp","DB_free","HDB_free","spectral")){
  if(!experiment %in% conditions$group) stop("Use one of ",paste(unique(conditions$group),collapse=", "))
  if(!metric %in% names(scores) || !is.numeric(scores[[metric]])) stop("Choose a numeric score from names(scores).")
  if(!all(methods %in% scores$method)) stop("Unknown method. Check unique(scores$method).")
  cells <- subset(conditions,group==experiment)
  ans <- cells[c("id","level")]
  for(m in methods){
    block <- scores[scores$method==m,]
    ans[[m]] <- round(block[[metric]][match(cells$id,block$id)],3)
  }
  rownames(ans) <- NULL
  ans
}
print(grid_means,digits=4,row.names=FALSE)
print(show_scores(),row.names=FALSE)
