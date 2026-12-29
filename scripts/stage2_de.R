# 重建 R1 和 R2。此脚本从已确认的样本索引读取真实表达数据。
root_arg <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(root_arg, "scripts", "stage2_common.R"), encoding="UTF-8")
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))
metadata <- file.path(root, "data", "metadata")
samples <- read_tsv(file.path(metadata, "samples.tsv"))
mapping <- read_tsv(file.path(metadata, "mapping.tsv"))

finish_stats <- function(features, lfc, p, model, cohort, tested, extra) {
    fdr <- rep(NA_real_, length(p))
    fdr[tested] <- p.adjust(p[tested], method="BH")
    stopifnot(all(is.finite(p[tested])), all(p[tested] >= 0 & p[tested] <= 1))
    data.frame(cohort=cohort, features, log2FC=lfc, p=p, FDR=fdr,
               direction=direction_of(lfc, fdr, tested, plan$cutoffs[[cohort]]),
               tested=as.integer(tested), model=model, extra, check.names=FALSE)
}

read_geo <- function(path) {
    handle <- gzfile(path, open="rt", encoding="UTF-8")
    on.exit(close(handle))
    preamble <- character()
    repeat {
        line <- readLines(handle, n=1, warn=FALSE)
        if (!length(line)) stop("缺少 GEO 矩阵起始标记")
        if (line == "!series_matrix_table_begin") break
        if (startsWith(line, "!Sample_data_processing") || startsWith(line, "!Series_overall_design")) {
            preamble <- c(preamble, line)
        }
    }
    tab <- read.delim(handle, check.names=FALSE, quote='"', comment.char="!",
                      colClasses="character")
    stopifnot(names(tab)[1] == "ID_REF", !anyDuplicated(tab[[1]]), !anyDuplicated(names(tab)))
    m <- as.matrix(tab[-1])
    storage.mode(m) <- "double"
    rownames(m) <- tab[[1]]
    list(matrix=m, metadata=preamble)
}

geo_design <- function(s, paired) {
    s$tissue <- factor(s$tissue, levels=c("normal", "tumor"))
    if (paired) {
        stopifnot(all(nzchar(s$pair_id)), all(table(s$pair_id, s$tissue) == 1L))
        s$pair <- factor(s$pair_id)
        model.matrix(~pair + tissue, data=s)
    } else {
        model.matrix(~tissue, data=s)
    }
}

fit_geo <- function(m, s, features, paired) {
    design <- geo_design(s, paired)
    stopifnot(qr(design)$rank == ncol(design))
    fit <- eBayes(lmFit(m, design))
    out <- finish_stats(features, fit$coefficients[, "tissuetumor"], fit$p.value[, "tissuetumor"],
                        if (paired) "paired_limma" else "unpaired_limma", s$cohort[1],
                        rep(TRUE, nrow(m)), data.frame(AveExpr=fit$Amean, t=fit$t[, "tissuetumor"],
                                                      B=fit$lods[, "tissuetumor"]))
    # 用组均值差及配对差均值检查肿瘤减正常的方向。
    expected <- rowMeans(m[, s$tissue == "tumor", drop=FALSE]) -
                rowMeans(m[, s$tissue == "normal", drop=FALSE])
    stopifnot(max(abs(out$log2FC - expected)) < 1e-8)
    out
}

quantile_table <- function(m, s, stage) {
    probabilities <- c(0, .01, .05, .25, .5, .75, .95, .99, 1)
    values <- t(apply(m, 2, quantile, probs=probabilities, names=FALSE))
    colnames(values) <- c("min", "q01", "q05", "q25", "median", "q75", "q95", "q99", "max")
    pooled <- matrix(unname(quantile(as.vector(m), probabilities)), nrow=1,
                     dimnames=list(NULL, colnames(values)))
    data.frame(cohort=s$cohort[1], stage=stage, sample_id=c(s$sample_id, "ALL"),
               tissue=c(s$tissue, "all"), rbind(values, pooled), neg=c(colSums(m < 0), sum(m < 0)),
               zero=c(colSums(m == 0), sum(m == 0)), missing=c(colSums(!is.finite(m)), sum(!is.finite(m))))
}

fit_geo_cohort <- function(cohort, cfg) {
    start <- proc.time()[["elapsed"]]
    all_rows <- samples[samples$cohort == cohort, , drop=FALSE]
    s <- all_rows[all_rows$include == "1", , drop=FALSE]
    stopifnot(sum(s$tissue == "tumor") == cfg$tumor, sum(s$tissue == "normal") == cfg$normal)
    stopifnot(identical(unique(s$project), cfg$platform), length(unique(s$local_path)) == 1L)
    raw <- read_geo(file.path(root, s$local_path[1]))
    stopifnot(setequal(colnames(raw$matrix), all_rows$sample_id), !anyDuplicated(s$sample_id))
    m <- raw$matrix[, s$sample_id, drop=FALSE]
    raw_m <- m
    stopifnot(all(is.finite(m)))
    if (cfg$transform == "log2") {
        stopifnot(all(m > 0))
        m <- log2(m)
    } else {
        stopifnot(cfg$transform == "identity")
    }
    writeLines(raw$metadata, file.path(qcdir, paste0(cohort, "_GEO_processing.txt")), useBytes=TRUE)
    q <- rbind(quantile_table(raw_m, s, "published"), quantile_table(m, s, "analysis_probe"))
    draw_vector(file.path(figdir, paste0(cohort, "_boxplot")), 12, 6.7, function() {
        par(mfrow=c(2,1), mar=c(3.6,4,2.5,1))
        palette <- ifelse(s$tissue == "tumor", "#B94C38", "#4A748B")
        for (stage in c("Published values", "Analysis scale")) {
            values <- if (stage == "Published values") raw_m else m
            boxplot(values, outline=FALSE, col=palette, xaxt="n", ylab="Expression",
                    main=paste(cohort, stage, sep=" | "))
            ix <- seq(1, ncol(values), by=5)
            axis(1, at=ix, labels=ix, cex.axis=.8)
            legend("topright", c("Normal", "Tumor"), fill=c("#4A748B", "#B94C38"),
                   bty="n", horiz=TRUE, cex=.8)
            mtext("Sample order in the quantile table", side=1, line=2, cex=.8)
        }
    })
    ann <- mapping[mapping$platform == cfg$platform, , drop=FALSE]
    stopifnot(!anyDuplicated(ann$probe_id))
    at <- match(rownames(m), ann$probe_id)
    raw_annot <- ann[at, , drop=FALSE]
    status <- ifelse(is.na(at), "not_on_platform", raw_annot$mapping_status)
    use <- status == "mapped" & grepl("^[0-9]+$", raw_annot$gene_id) & nzchar(raw_annot$symbol)
    status[status == "mapped" & !use] <- "invalid_gene_mapping"
    retained <- m[use, , drop=FALSE]
    genes <- raw_annot$gene_id[use]
    groups <- split(seq_along(genes), genes)
    symbols <- raw_annot$symbol[use]
    choices <- lapply(groups, function(indices) sort(unique(symbols[indices]), method="radix"))
    features <- data.frame(feature_id=names(groups), gene_id=names(groups),
                           symbol=vapply(choices, function(x) if (length(x)==1L) x else "", ""),
                           mapping_status=ifelse(lengths(choices)==1L, "mapped", "gene_symbol_conflict"),
                           probes=lengths(groups))
    collapsed <- retained[vapply(groups, function(x) x[1], 0L), , drop=FALSE]
    rownames(collapsed) <- features$feature_id
    for (i in which(lengths(groups)>1L)) {
        collapsed[i, ] <- apply(retained[groups[[i]], , drop=FALSE], 2, median)
    }
    stopifnot(nrow(collapsed) == nrow(features), !anyDuplicated(features$gene_id))
    probe_audit <- data.frame(cohort=cohort, probe_id=rownames(m), gene_id=raw_annot$gene_id,
                              symbol=raw_annot$symbol, status=status, retained=as.integer(use))
    write_tsv(probe_audit, file.path(qcdir, paste0(cohort, "_probe_mapping.tsv")))
    write_tsv(s, file.path(input, paste0(cohort, "_samples.tsv")))
    write_tsv(features, file.path(input, paste0(cohort, "_features.tsv")))
    writeBin(as.double(collapsed), file.path(input, paste0(cohort, "_gene_expression.f64")), size=8, endian="little")
    q <- rbind(q, quantile_table(collapsed, s, "analysis_gene"))
    write_tsv(q, file.path(qcdir, paste0(cohort, "_quantiles.tsv")))
    paired <- cfg$pairs > 0
    result <- fit_geo(collapsed, s, features, paired)
    write_tsv(result, file.path(main, paste0(cohort, "_DE.tsv")))
    if (paired) write_tsv(fit_geo(collapsed, s, features, FALSE),
                          file.path(sens, paste0(cohort, "_unpaired_DE.tsv")))
    elapsed <- proc.time()[["elapsed"]] - start
    cat(cohort, "探针", nrow(m), "基因", nrow(features), "秒", elapsed, "\n")
    data.frame(cohort=cohort, platform=cfg$platform, total_samples=nrow(all_rows), tumor=cfg$tumor,
               normal=cfg$normal, pairs=cfg$pairs, probes=nrow(m), mapped_probes=sum(use),
               ambiguous=sum(status=="ambiguous"), unmapped=sum(!use & status!="ambiguous"),
               genes=nrow(features), multiple_probe_genes=sum(features$probes > 1L),
               conflicting_gene_symbols=sum(features$mapping_status != "mapped"),
               transform=cfg$transform, unit=cfg$unit, seconds=elapsed)
}

geo_qc <- do.call(rbind, lapply(names(plan$geo), function(cohort) fit_geo_cohort(cohort, plan$geo[[cohort]])))
write_tsv(geo_qc, file.path(qcdir, "GEO_preprocessing.tsv"))

fit_tcga <- function(m, s, features, tag, adjust_project=FALSE) {
    start <- proc.time()[["elapsed"]]
    stopifnot(identical(colnames(m), s$file_id), !anyDuplicated(s$file_id))
    s$tissue <- factor(s$tissue, levels=c("normal","tumor"))
    design <- if (adjust_project) model.matrix(~project+tissue, data=s) else model.matrix(~tissue, data=s)
    stopifnot(qr(design)$rank == ncol(design))
    d <- DGEList(m, group=s$tissue)
    keep <- filterByExpr(d, design=design)
    stopifnot(any(keep), !all(keep))
    d <- d[keep, , keep.lib.sizes=FALSE]
    d <- calcNormFactors(d, method="TMM")
    d <- estimateDisp(d, design=design)
    if (adjust_project) {
        fit <- glmQLFit(d, design=design)
        test <- glmQLFTest(fit, coef=match("tissuetumor", colnames(design)))
        statistic <- test$table$F
    } else {
        fit <- glmFit(d, design=design)
        test <- glmLRT(fit, coef=match("tissuetumor", colnames(design)))
        statistic <- test$table$LR
    }
    stopifnot(identical(rownames(test$table), features$feature_id[keep]))
    lfc <- p <- logcpm <- stat <- rep(NA_real_, nrow(m))
    lfc[keep] <- test$table$logFC
    p[keep] <- test$table$PValue
    logcpm[keep] <- test$table$logCPM
    stat[keep] <- statistic
    out <- finish_stats(features, lfc, p, tag, "TCGA", keep, data.frame(logCPM=logcpm, statistic=stat))
    dest <- if (tag == "dedup_LRT") file.path(main, "TCGA_DE.tsv") else file.path(sens, paste0("TCGA_", tag, "_DE.tsv"))
    write_tsv(out, dest)
    norms <- data.frame(sample_id=s$sample_id, project=s$project, patient_id=s$patient_id, tissue=s$tissue,
                        file_id=s$file_id, raw_library=colSums(m), filtered_library=d$samples$lib.size,
                        TMM=d$samples$norm.factors, effective_library=with(d$samples, lib.size*norm.factors))
    write_tsv(norms, file.path(qcdir, paste0("TCGA_", tag, "_libraries.tsv")))
    elapsed <- proc.time()[["elapsed"]] - start
    cat("TCGA", tag, "纳入", ncol(m), "检验", sum(keep), "秒", elapsed, "\n")
    data.frame(model=tag, tumor=sum(s$tissue=="tumor"), normal=sum(s$tissue=="normal"),
               input_features=nrow(m), tested=sum(keep), filtered=sum(!keep),
               common_dispersion=d$common.dispersion, min_TMM=min(norms$TMM), max_TMM=max(norms$TMM),
               min_raw_library=min(norms$raw_library), max_raw_library=max(norms$raw_library),
               seconds=elapsed)
}

s <- read_tsv(file.path(input, "TCGA_libraries.tsv"))
features <- read_tsv(file.path(input, "TCGA_features.tsv"))
features$mapping_status <- ifelse(nzchar(features$symbol), "mapped", "symbol_missing")
raw_path <- file.path(input, "TCGA_counts.i32")
expected <- nrow(features) * nrow(s)
stopifnot(file.size(raw_path) == 4 * expected)
m <- matrix(readBin(raw_path, what="integer", n=expected, size=4, endian="little"),
            nrow=nrow(features), dimnames=list(features$feature_id, s$file_id))
keep <- s$include=="1"
stopifnot(sum(keep)==675L, length(keep)==698L, !anyNA(m), all(m>=0L),
          !anyDuplicated(paste(s$patient_id[keep], s$tissue[keep])))
tcga_qc <- rbind(
    fit_tcga(m[, keep], s[keep, ], features, "dedup_LRT"),
    fit_tcga(m, s, features, "all_libraries_LRT"),
    fit_tcga(m[, keep], s[keep, ], features, "dedup_project_QL", TRUE)
)
write_tsv(tcga_qc, file.path(qcdir, "TCGA_preprocessing.tsv"))
capture.output(sessionInfo(), file=file.path(qcdir, "R_sessionInfo.txt"))
