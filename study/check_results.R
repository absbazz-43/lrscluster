source("study/design.R")
read_study <- function(n) read.csv(paste0("study/results/",n,".csv"),na.strings=c("NA",""))
raw <- read_study("fits")
summary_cells <- read_study("by_condition")
primary_means <- read_study("primary_means")
s <- read_study("stability_runs")
b <- read_study("band_runs")
m <- read_study("memory")
ok <- is.na(raw$error) | !nzchar(raw$error)
stopifnot(all(ok[raw$method %in% primary_means$method]))
stopifnot(nrow(raw)==40350L,nrow(summary_cells)==1345L,
  !anyDuplicated(raw[c("id","rep","method")]),
  all(table(raw$id,raw$method) %in% c(0,30)),
  all(is.finite(raw$seconds[ok])),
  all(raw$seconds[ok]>=0),all(is.finite(raw$test_ari[raw$id<=60 & ok])),
  all(is.na(raw$ari[raw$id>60])),all(abs(raw$ari[raw$id<=60 & ok])<=1+1e-8),
  all(raw$noise[ok]>=0 & raw$noise[ok]<=1),all(raw$k_found[ok]>=0),
  nrow(s)==2380L,nrow(b)==900L,nrow(m)==56L,all(is.finite(s$agreement)),
  !anyDuplicated(s[c("id","rep","method")]), !anyDuplicated(m[c("id","method")]),
  !anyDuplicated(b[c("angle","rep","standardized","method")]))
for(i in seq_len(nrow(primary_means))){
  x <- subset(raw,method==primary_means$method[i] & id<=60)
  stopifnot(nrow(x)==1800,abs(mean(x$test_ari)-primary_means$test_ARI[i])<1e-10)
}
v <- subset(raw,method=="LRS")
y <- merge(v,subset(raw,method=="KMpp"),by=c("id","rep"))
p <- subset(read_study("paired_grid_means"),method=="KMpp")
stopifnot(nrow(y)==1800,abs(mean(y$test_ari.x-y$test_ari.y)-p$delta)<1e-10)
cat("Verified fit counts, score ranges, independent means, paired LRS comparison and diagnostic coverage.\n")
cat(sum(!ok), "logged failures. See study/results/issues.csv for details.\n")
