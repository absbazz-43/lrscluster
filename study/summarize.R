source("study/design.R")
dir.create("study/results",showWarnings=FALSE)
save_table <- function(d,n) write.csv(d,file.path("study/results",paste0(n,".csv")),row.names=FALSE,na="")
read_stack <- function(path,pattern) {
  fs <- list.files(path,pattern=pattern,full.names=TRUE)
  stopifnot(length(fs)>0L)
  do.call(rbind,lapply(fs,read.csv,stringsAsFactors=FALSE,check.names=FALSE))
}
avg <- function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
grouped <- function(dat,keys,fun) {
  block <- split(dat,interaction(dat[keys],drop=TRUE,lex.order=TRUE))
  z <- do.call(rbind,lapply(block,function(b) cbind(b[1,keys,drop=FALSE],fun(b))))
  rownames(z)<-NULL
  z
}
# Recompute from checkpoints when present. Otherwise use the included run tables.
read_or_use <- function(folder,pattern,table) {
  if(length(list.files(folder,pattern=pattern))) read_stack(folder,pattern) else
    read.csv(paste0("study/results/",table,".csv"),na.strings=c("","NA"))
}
a <- read_or_use("study/runs","[.]csv$","fits")
a <- a[order(a$id,a$rep,a$method),]
a$error[is.na(a$error)] <- ""
a$warning[is.na(a$warning)] <- ""
stopifnot(!anyDuplicated(a[c("id","rep","method")]),identical(sort(unique(a$id)),design$id))
stopifnot(all(table(a$id,a$method) %in% c(0,30)),all(a$rep %in% 1:30))
save_table(a,"fits")
save_table(design,"design")
a <- merge(design[,c("id","group","level","n","p","k")],a,by="id")
success <- a[a$error=="",]
stat <- function(b){
  ok <- b$error==""
  v <- b[ok,]
  se <- sd(v$test_ari,na.rm=TRUE)/sqrt(sum(is.finite(v$test_ari)))
  data.frame(attempts=nrow(b),successful=sum(ok),warnings=sum(nzchar(b$warning)),
    train_ARI=avg(v$ari),raw_ARI=avg(v$raw_ari),test_ARI=avg(v$test_ari),test_SD=sd(v$test_ari,na.rm=TRUE),
    test_MCSE=se,NMI=avg(v$nmi),silhouette=avg(v$silhouette),silhouette_valid=sum(is.finite(v$silhouette)),
    DB_index=avg(v$db_index),DB_valid=sum(is.finite(v$db_index)),median_seconds=median(v$seconds),
    mean_seconds=avg(v$seconds),mean_k=avg(v$k_found),correct_k=avg(v$k_found==v$k),
    noise_share=avg(v$noise),no_clusters=avg(v$k_found==0),multiple_groups=avg(v$k_found>1))
}
res <- grouped(a,c("id","group","level","n","p","k","method"),stat)
save_table(res,"by_condition")
save_table(res[res$group=="null",],"null_results")
save_table(a[nzchar(a$error)|nzchar(a$warning),],"issues")
primary <- c("LRS","KM1","KM10","KMpp","DB_free","DB_k","HDB_free","HDB_k")
pr <- subset(res,group!="null" & method %in% primary)
stopifnot(nrow(pr)==60*8)
overall <- grouped(pr,"method",function(b) data.frame(cells=nrow(b),train_ARI=avg(b$train_ARI),
    test_ARI=avg(b$test_ARI),raw_ARI=avg(b$raw_ARI),NMI=avg(b$NMI),noise_share=avg(b$noise_share),
    correct_k=avg(b$correct_k),median_cell_seconds=median(b$median_seconds)))
save_table(overall[order(-overall$test_ARI),],"primary_means")
ref <- subset(success,method=="LRS",select=c(id,rep,test_ari))
names(ref)[3] <- "LRS"
paired <- merge(subset(success,method!="LRS" & group!="null"),ref,by=c("id","rep"))
paired$delta <- paired$LRS-paired$test_ari
diffs <- grouped(paired,c("id","group","level","method"),function(b){
  d <- b$delta[is.finite(b$delta)]
  n <- length(d)
  radius <- if(n>1) qt(.975,n-1)*sd(d)/sqrt(n) else NA_real_
  p <- if(n<2) NA_real_ else if(sd(d)==0) as.numeric(mean(d)==0) else t.test(d)$p.value
  data.frame(n=n,delta=mean(d),lo=mean(d)-radius,hi=mean(d)+radius,
             wins=sum(d>1e-9),ties=sum(abs(d)<=1e-9),losses=sum(d< -1e-9),p=p)
})
diffs$p_holm <- p.adjust(diffs$p,method="holm")
save_table(diffs,"paired_test_ARI")
pool <- grouped(diffs,"method",function(b){
  se <- sqrt(sum(((b$hi-b$delta)/qt(.975,b$n-1))^2))/nrow(b)
  data.frame(cells=nrow(b),delta=avg(b$delta),lo=avg(b$delta)-1.96*se,hi=avg(b$delta)+1.96*se,
             above_005=sum(b$delta>.05),within_005=sum(abs(b$delta)<=.05),below_minus005=sum(b$delta< -.05))
})
save_table(pool,"paired_grid_means")
ss <- read_or_use("study/checks","^s.*[.]csv$","stability_runs")
ss <- subset(ss,!(id %in% 35:43 & method=="LRS_gap"))
ss <- ss[order(ss$id,ss$method,ss$rep),]
stopifnot(!anyDuplicated(ss[,1:3]),nrow(ss)==2380L)
save_table(ss,"stability_runs")
save_table(grouped(ss,c("id","method"),function(b)
 data.frame(repeats=nrow(b),agreement=avg(b$agreement),valid=sum(!is.na(b$agreement)),
 nontrivial=sum(b$nontrivial,na.rm=TRUE),agreement_nontrivial=avg(b$agreement[which(b$nontrivial)]))),"stability")
memory <- read_or_use("study/checks","^m.*[.]csv$","memory")
stopifnot(nrow(memory)==56L)
save_table(memory,"memory")
cat(nrow(a),"fits,",nrow(res),"method-condition summaries,",sum(nzchar(a$error)),"errors\n")
print(overall)
bands <- read_or_use("study/checks","^b.*[.]csv$","band_runs")
stopifnot(nrow(bands)==900L)
check <- merge(subset(bands,angle==0 & !standardized),subset(a,id==38),by=c("rep","method"))
stopifnot(nrow(check)==150L,max(abs(check$test_ARI-check$test_ari)) < 1e-8)
save_table(bands,"band_runs")
save_table(grouped(bands,c("angle","standardized","method"),function(b)
 data.frame(train_ARI=avg(b$train_ARI),test_ARI=avg(b$test_ARI),
            test_MCSE=sd(b$test_ARI)/sqrt(nrow(b)))),"band_sensitivity")
