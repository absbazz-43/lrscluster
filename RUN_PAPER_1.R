# Open lrsclust.Rproj. In a fresh R session run source("RUN_PAPER_1.R").
# Rebuilds Paper1/output from archived fits. No optional packages needed.
# Original results and scripts are left untouched. See Paper1/README.md for full refits.
local({
  stopifnot(file.exists("load_lrs.R"))
  root <- getwd()
  dest <- file.path(root,"Paper1","output")
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  stage <- tempfile("lrs-paper-")
  dir.create(stage)
  on.exit({setwd(root);unlink(stage,recursive=TRUE)},add=TRUE)
  for(f in c("R","load_lrs.R","START_HERE.R","study","automatic","plot_study.R")){
    if(!file.copy(f,stage,recursive=dir.exists(f))) stop("Cannot stage ",f)
  }
  setwd(stage)
  # Isolate each sourced script in its own environment.
  run <- function(path){
    message("Running ",path)
    e <- new.env(parent=globalenv())
    sys.source(path,envir=e)
    invisible(e)
  }
  source("load_lrs.R",local=TRUE)
  source("study/design.R",local=TRUE)
  chk <- run("study/check_results.R")
  # Scripts using nested source() expect the project root and global functions.
  source("automatic/summary.R",local=TRUE)
  stopifnot(length(unique(z$data_seed))==670,
            all(table(z$data_seed,z$method)[,c("rotation","gap","silhouette")]==1))
  put <- function(a,name) write.csv(a,file.path(dest,paste0(name,".csv")),row.names=FALSE)
  cells <- chk$summary_cells
  rawfits <- chk$raw
  recomputed <- aggregate(test_ari~id+method,rawfits[rawfits$id<=60,],mean)
  match_cells <- merge(cells,recomputed,by=c("id","method"))
  stopifnot(nrow(match_cells)==sum(cells$id<=60),max(abs(match_cells$test_ARI-match_cells$test_ari))<1e-9)
  put(chk$primary_means,"T1_grid")
  put(subset(cells,group=="geometry"),"T2_geometry")
  put(subset(cells,group %in% c("features","rotated","signal")),"T3_dimensions")
  put(results,"T4_selection")
  put(pairs,"S1_paired_selection")
  put(read.csv("study/results/band_sensitivity.csv"),"S2_scaling")
  put(read.csv("automatic/weight_sensitivity.csv"),"S3_weight")
  put(read.csv("study/results/paired_grid_means.csv"),"S4_grid_differences")
  put(subset(cells,group=="size"),"S5_sample_size")
  box <- read.csv("automatic/uniform_reference.csv")
  stopifnot(nrow(box)==100,!anyDuplicated(box$rep))
  put(data.frame(reference="matched uniform",n=nrow(box),false_splits=sum(box$k_hat>1)),"S6_uniform")
  # Extra paired intervals for exploratory manuscript illustrations, unadjusted.
  contrast <- function(cell,a,b){
    x <- rawfits[rawfits$id==cell,]
    j <- merge(x[x$method==a,],x[x$method==b,],by="rep")
    delta <- j$test_ari.x-j$test_ari.y
    stopifnot(length(delta)==30,all(is.finite(delta)))
    half <- qt(.975,29)*sd(delta)/sqrt(30)
    data.frame(id=cell,first=a,second=b,n=30,difference=mean(delta),
               lower=mean(delta)-half,upper=mean(delta)+half)
  }
  contrasts <- rbind(contrast(38,"LRS_margin","LRS"),contrast(38,"LRS_margin","KMpp"),
                     contrast(15,"LRS_sparse","LRS"),contrast(15,"LRS_sparse","SparseKM"))
  put(contrasts,"T2_T3_paired")
  print(contrasts)
  d <- generate(design[38,],1)
  draw <- function(){
    pdf(file.path(dest,"F1_bands.pdf"),width=9,height=6)
    on.exit(dev.off())
    for(w in c(0,10)){
      fit <- lrs(d$x,k=3,min_size=3,margin_weight=w,seed=42)
      a <- adjusted_rand(d$truth,predict(fit,d$test))
      tag <- if(w==0)"LRS" else "LRS_margin"
      expected <- subset(rawfits,id==38 & rep==1 & method==tag)$test_ari
      stopifnot(length(expected)==1,abs(a-expected)<1e-9)
      plot_boundary(fit,d$x)
      mtext(sprintf("Weight %d   |   Test ARI %.3f   |   Training rows shown",w,a),side=1,line=3.9)
    }
  }
  draw()
  # Replay a single automatic band fit using its original, independent seed.
  s <- design[38,]; s$id <- 1040L
  d2 <- generate(s,1)
  record <- subset(z,scenario=="bands" & method=="rotation" & rep==1)
  auto <- select_k(d2$x,k_max=6,criterion="auto",null="rotation",B=99L,seed=record$fit_seed)
  stopifnot(auto$k==record$k_hat,abs(adjusted_rand(d2$truth,predict(auto$selected_fit,d2$test))-record$test_ARI)<1e-9)
  put(auto$selected_fit$selection_table,"F2_node_decisions")
  local({
    pdf(file.path(dest,"F2_tree.pdf"),width=10,height=6.5)
    on.exit(dev.off())
    plot_tree(auto$selected_fit)
    plot_selection(auto$selected_fit)
  })
  source("plot_study.R",local=TRUE)
  source("START_HERE.R",local=TRUE)
  copy <- function(from,to) stopifnot(file.copy(from,file.path(dest,to),overwrite=TRUE))
  copy("study/visual_comparison.pdf","F3_benchmark.pdf")
  copy("results/beginner_iris/LRS_visuals.pdf","F4_iris.pdf")
  copy("results/beginner_iris/comparison.csv","T5_iris.csv")
  copy("results/beginner_iris/assignments.csv","S7_iris_assignments.csv")
  copy("results/beginner_iris/prediction_path.csv","S8_iris_path.csv")
  inputs <- c("study/results/fits.csv","study/results/design.csv","automatic/replicates.csv","automatic/uniform_reference.csv")
  writeLines(c(capture.output(sessionInfo()),"Input MD5 checksums",capture.output(print(tools::md5sum(inputs)))),file.path(dest,"session.txt"))
  message("Paper 1 outputs ready in ",dest)
})
