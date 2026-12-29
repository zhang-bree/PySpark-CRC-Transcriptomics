# 用已有 TMM 因子计算单基因 log2-CPM，方向在 ROC 之前由发现集合确定。
source(file.path(commandArgs(trailingOnly=TRUE)[1],"scripts","stage3_common.R"),encoding="UTF-8")
suppressPackageStartupMessages(library(pROC))
suppressPackageStartupMessages(library(edgeR))
settings <- plan$ROC
audit <- read_tsv(file.path(main,"original_hubs_stage2_audit.tsv"))
ref <- unlist(settings$AUC_reference)
orig <- names(ref)
ranking <- read_tsv(file.path(main,"STRING_Degree_rank.tsv"))
degree <- ranking$symbol[ranking$top10=="1"]
stopifnot(length(orig)==10L,length(degree)==10L)
locked <- read_tsv(file.path(main,"common_DEG_locked.tsv"))

geo_dir <- setNames(vapply(orig,function(g) {
    x <- as.numeric(audit$effect[audit$symbol==g & audit$cohort!="TCGA"])
    stopifnot(length(x)==3L,all(is.finite(x)))
    if (all(x>0)) "up" else if (all(x<0)) "down" else NA_character_
},""),orig)
network_dir <- setNames(locked$direction[match(degree,locked$symbol)],degree)
shared <- intersect(orig,degree)
stopifnot(identical(unname(geo_dir[shared]),unname(network_dir[shared])))
genes <- unique(c(orig,degree))
directions <- c(geo_dir,network_dir[setdiff(degree,orig)])

features <- read_tsv(file.path(input,"TCGA_features.tsv"))
libraries <- read_tsv(file.path(input,"TCGA_libraries.tsv"))
norms <- read_tsv(file.path(stage2,"qc","TCGA_dedup_LRT_libraries.tsv"))
included <- libraries$include=="1"
s <- libraries[included,]
at <- match(s$file_id,norms$file_id)
stopifnot(!anyNA(at),!anyDuplicated(at),length(at)==nrow(norms),
          identical(s$patient_id,norms$patient_id[at]),identical(s$tissue,norms$tissue[at]),
          sum(s$tissue=="tumor")==settings$sample_count$tumor,sum(s$tissue=="normal")==settings$sample_count$normal)
size <- as.numeric(norms$effective_library[at])
stopifnot(all(is.finite(size)),all(size>0),
          isTRUE(all.equal(size,as.numeric(norms$filtered_library[at])*as.numeric(norms$TMM[at]),tolerance=1e-12)))
matches <- setNames(lapply(genes,function(g) which(features$symbol==g)),genes)
unique_row <- vapply(matches,length,1L)==1L
indices <- vapply(matches[unique_row],function(x) x[[1]],1L)
path <- file.path(input,"TCGA_counts.i32")
expected <- nrow(features)*nrow(libraries)
stopifnot(file.size(path)==4*expected)
values <- matrix(readBin(path,what="integer",n=expected,size=4,endian="little"),nrow=nrow(features))
counts <- values[indices,included,drop=FALSE]
rm(values)
stopifnot(!anyNA(counts),all(counts>=0))
rownames(counts) <- names(indices)
scores <- edgeR::cpm(counts,lib.size=size,log=TRUE,prior.count=settings$prior_count)
stopifnot(all(is.finite(scores)),!anyDuplicated(paste(s$patient_id,s$tissue)))

# 按患者的取材类型分层，每次抽中患者时成组保留其全部组织。
patient_indices <- split(seq_len(nrow(s)),s$patient_id)
patient_stratum <- vapply(patient_indices,function(ix) paste(sort(s$tissue[ix]),collapse="+"),"")
strata <- split(patient_indices,patient_stratum)
set.seed(settings$seed)
replicates <- replicate(settings$boot_replicates,unlist(lapply(strata,function(block)
    block[sample.int(length(block),length(block),replace=TRUE)]),use.names=FALSE),simplify=FALSE)
stopifnot(all(vapply(replicates,function(ix) sum(s$tissue[ix]=="normal")==51L &&
                  sum(s$tissue[ix]=="tumor")==624L,FALSE)))

curves <- list()
boot_values <- list()
summary <- lapply(genes,function(g) {
    basis <- if (g %in% orig) "concordant sign in three GEO coefficients" else "locked four-cohort DEG direction"
    direction <- unname(directions[g])
    n_match <- length(matches[[g]])
    status <- if (n_match!=1L) "unavailable_nonunique_or_missing_feature" else
              if (is.na(direction)) "unavailable_uncertain_direction" else "ok"
    feature <- if (n_match==1L) features$feature_id[matches[[g]]] else NA_character_
    base <- data.frame(symbol=g,feature_id=feature,matched_features=n_match,direction=direction,basis=basis,
                       scale=settings$scale, status=status, stringsAsFactors=FALSE)
    if (status!="ok") return(data.frame(base,n_tumor=NA_integer_,n_normal=NA_integer_,n_patients=NA_integer_,
                                         auc=NA_real_,ci_lower=NA_real_,ci_upper=NA_real_,boot_n=0L))
    orientation <- if (direction=="up") "<" else ">"
    score <- scores[g,]
    fit <- pROC::roc(s$tissue,score,levels=c("normal","tumor"),direction=orientation,quiet=TRUE)
    boots <- vapply(replicates,function(ix) as.numeric(pROC::auc(pROC::roc(
        s$tissue[ix],score[ix],levels=c("normal","tumor"),direction=orientation,quiet=TRUE))),0.0)
    stopifnot(all(is.finite(boots)))
    interval <- unname(quantile(boots,c(.025,.975),type=7))
    curves[[g]] <<- data.frame(symbol=g,false_positive_rate=1-fit$specificities,
                               sensitivity=fit$sensitivities,threshold=fit$thresholds)
    boot_values[[g]] <<- data.frame(symbol=g,replicate=seq_along(boots),auc=boots)
    data.frame(base,n_tumor=sum(s$tissue=="tumor"),n_normal=sum(s$tissue=="normal"),
               n_patients=length(patient_indices),auc=as.numeric(pROC::auc(fit)),
               ci_lower=interval[1],ci_upper=interval[2],boot_n=length(boots))
})
estimates <- do.call(rbind,summary)
estimates$original_auc <- unname(ref[estimates$symbol])
estimates$auc_delta <- estimates$auc-estimates$original_auc
a <- estimates[match(orig,estimates$symbol),]
b <- estimates[match(degree,estimates$symbol),]
b$degree_order <- seq_len(nrow(b))
write_tsv(a,file.path(main,"ROC_A_original_hubs.tsv"))
write_tsv(b,file.path(main,"ROC_B_Degree_hubs.tsv"))
write_tsv(a[c("symbol","auc","ci_lower","ci_upper","original_auc","auc_delta","status")],
          file.path(main,"ROC_original_AUC_comparison.tsv"))
write_tsv(do.call(rbind,curves),file.path(main,"ROC_curve_points.tsv"))
write_tsv(do.call(rbind,boot_values),file.path(main,"ROC_bootstrap_auc.tsv"))
strata_summary <- data.frame(stratum=names(strata),patients=lengths(strata))
write_tsv(strata_summary,file.path(main,"ROC_patient_bootstrap_strata.tsv"))
capture.output(sessionInfo(),file=file.path(main,"R_stage3_sessionInfo.txt"))
cat("pROC",as.character(packageVersion("pROC")),";",length(patient_indices),"patients;",
    settings$boot_replicates,"replicates per evaluated gene\n")
