# R 独立完成基因键统一、方向判定、同向交集及绘图。
source(file.path(commandArgs(trailingOnly=TRUE)[1], "scripts", "stage2_common.R"), encoding="UTF-8")
cohorts <- c(names(plan$geo), "TCGA")

load_stats <- function(path, cohort) {
    x <- read_tsv(path)
    stopifnot(all(x$cohort == cohort), !anyDuplicated(x$feature_id))
    x$log2FC <- as.numeric(x$log2FC)
    x$p <- as.numeric(x$p)
    x$FDR <- as.numeric(x$FDR)
    x$tested <- as.integer(x$tested) == 1L
    calls <- direction_of(x$log2FC, x$FDR, x$tested, plan$cutoffs[[cohort]])
    stopifnot(identical(calls, x$direction))
    x
}

harmonize <- function(x) {
    symbol <- chartr("abcdefghijklmnopqrstuvwxyz", "ABCDEFGHIJKLMNOPQRSTUVWXYZ", trimws(ifelse(is.na(x$symbol), "", x$symbol)))
    status <- ifelse(x$mapping_status != "mapped", x$mapping_status,
                     ifelse(!grepl("^[A-Z0-9][A-Z0-9._-]*$", symbol), "invalid_or_missing_symbol", "accepted"))
    candidates <- which(status == "accepted")
    key <- paste(x$cohort[candidates], symbol[candidates], sep="\t")
    duplicated_rows <- duplicated(key) | duplicated(key, fromLast=TRUE)
    geo <- candidates[x$cohort[candidates] != "TCGA"]
    ids_by_symbol <- split(x$gene_id[geo], symbol[geo])
    conflicts <- names(ids_by_symbol)[vapply(ids_by_symbol, function(ids) length(unique(ids)) > 1, FALSE)]
    status[candidates[duplicated_rows]] <- "duplicate_symbol_in_cohort"
    status[status=="accepted" & symbol %in% conflicts] <- "conflicting_GEO_entrez"
    data.frame(x, canonical_symbol=symbol, harmonization_status=status, check.names=FALSE)
}

combine_stats <- function(inputs) {
    required <- c("cohort","feature_id","gene_id","symbol","mapping_status","log2FC","p","FDR","direction","tested")
    do.call(rbind, lapply(inputs, function(d) d[required]))
}

presence_table <- function(index) {
    ok <- index[index$harmonization_status=="accepted", ]
    stopifnot(!anyDuplicated(paste(ok$cohort, ok$canonical_symbol)))
    keys <- sort(unique(ok$canonical_symbol), method="radix")
    out <- data.frame(canonical_symbol=keys)
    effects <- matrix(NA_real_, nrow=length(keys), ncol=length(cohorts))
    for (i in seq_along(cohorts)) {
        d <- ok[ok$cohort==cohorts[i], ]
        at <- match(keys, d$canonical_symbol)
        out[[cohorts[i]]] <- ifelse(is.na(at), "missing", d$direction[at])
        effects[, i] <- d$log2FC[at]
    }
    calls <- as.matrix(out[cohorts])
    out$available_cohorts <- rowSums(calls != "missing")
    out$tested_cohorts <- rowSums(calls!="missing" & calls!="untested")
    out$up_cohorts <- rowSums(calls=="up")
    out$down_cohorts <- rowSums(calls=="down")
    out$direction_conflict <- as.integer(out$up_cohorts > 0 & out$down_cohorts > 0)
    out$opposite_effect_sign <- as.integer(rowSums(effects > 0, na.rm=TRUE)>0 &
                                           rowSums(effects < 0, na.rm=TRUE)>0)
    out
}

intersections <- function(index) {
    valid <- index[index$harmonization_status == "accepted", ]
    do.call(rbind, lapply(c("up","down"), function(call) {
        sets <- lapply(cohorts, function(cohort) valid$canonical_symbol[valid$cohort==cohort & valid$direction==call])
        keys <- sort(Reduce(intersect, sets), method="radix")
        data.frame(canonical_symbol=keys, direction=rep(call, length(keys)))
    }))
}

# 先验证重复符号、跨 GPL 的冲突及方向相反均无法进入同向交集。
toy <- expand.grid(cohort=cohorts, symbol=c("same","opposite","different"), stringsAsFactors=FALSE)
toy$feature_id <- seq_len(nrow(toy))
toy$gene_id <- rep(c("100","200","300"), each=4)
toy$gene_id[toy$cohort=="GSE74602" & toy$symbol=="different"] <- "301"
toy$mapping_status <- "mapped"
toy$direction <- ifelse(toy$cohort=="TCGA" & toy$symbol=="opposite", "down", "up")
toy <- rbind(toy, transform(toy[1, ], symbol="DUP"), transform(toy[1, ], symbol="dup"))
toy_index <- harmonize(toy)
stopifnot(identical(intersections(toy_index)$canonical_symbol, "SAME"),
          sum(toy_index$harmonization_status=="duplicate_symbol_in_cohort")==2L,
          sum(toy_index$harmonization_status=="conflicting_GEO_entrez")==4L)

inputs <- setNames(lapply(cohorts, function(cohort) load_stats(file.path(main, paste0(cohort, "_DE.tsv")), cohort)), cohorts)
index <- harmonize(combine_stats(inputs))
outdir <- file.path(main, "intersection_R")
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
profile <- presence_table(index)
common <- intersections(index)
stopifnot(setequal(common$canonical_symbol[common$direction=="up"], profile$canonical_symbol[profile$up_cohorts==4L]),
          setequal(common$canonical_symbol[common$direction=="down"], profile$canonical_symbol[profile$down_cohorts==4L]))
write_tsv(index, file.path(outdir, "gene_index.tsv"))
write_tsv(index[index$harmonization_status!="accepted", ], file.path(outdir, "mapping_exclusions.tsv"))
write_tsv(profile, file.path(outdir, "coverage_and_direction.tsv"))
write_tsv(profile[profile$direction_conflict==1L, ], file.path(outdir, "direction_conflicts.tsv"))
write_tsv(profile[profile$tested_cohorts<4L, ], file.path(outdir, "missing_or_untested.tsv"))
for (d in c("up","down")) write_tsv(common[common$direction==d, ], file.path(outdir, paste0("common_", d, ".tsv")))
write_tsv(common, file.path(outdir, "common_all.tsv"))
long_common <- merge(common, index[index$harmonization_status=="accepted", ], by=c("canonical_symbol","direction"))
stopifnot(nrow(long_common)==4L*nrow(common))
write_tsv(long_common, file.path(outdir, "common_per_cohort_statistics.tsv"))

# 记录全部 15 个相交组合。交集图只决定展示顺序，原始组数完整落盘。
patterns <- do.call(rbind, lapply(c("up","down"), function(d) {
    membership <- as.matrix(profile[cohorts])==d
    membership_id <- as.integer(membership %*% c(8,4,2,1))
    bit_columns <- t(vapply(1:15, function(i) as.integer(intToBits(i))[4:1], integer(4)))
    colnames(bit_columns) <- cohorts
    data.frame(direction=d, combination=1:15, count=tabulate(membership_id+1, nbins=16)[-1],
               bit_columns, check.names=FALSE)
}))
write_tsv(patterns, file.path(outdir, "intersection_patterns.tsv"))

variants <- if (Sys.getenv("CHEN_STAGE2_PRIMARY_ONLY")=="1") character() else c("all_libraries_LRT","dedup_project_QL")
for (tag in variants) {
    alternate <- inputs
    alternate[["TCGA"]] <- load_stats(file.path(sens, paste0("TCGA_", tag, "_DE.tsv")), "TCGA")
    alternate_common <- intersections(harmonize(combine_stats(alternate)))
    write_tsv(alternate_common, file.path(sens, paste0("common_with_TCGA_", tag, ".tsv")))
}

colors <- c(up="#A83D32", down="#286786", not_DE="#A9A9A9")
draw_vector(file.path(figdir, "four_cohort_volcano"), 11, 8.5, function() {
    par(mfrow=c(2,2), mar=c(4.1,4.3,3,1))
    for (cohort in cohorts) {
        d <- inputs[[cohort]]
        d <- d[d$tested, ]
        cutoff <- plan$cutoffs[[cohort]]
        y <- -log10(pmax(.Machine$double.xmin, d$FDR))
        ord <- order(d$direction!="not_DE")
        x_label <- if (cohort=="GSE74602") "Published-scale difference (tumor - normal)" else
                   "log2 fold change (tumor - normal)"
        plot(d$log2FC[ord], y[ord], pch=16, cex=.39, col=colors[d$direction[ord]],
             xlab=x_label, ylab="-log10 BH FDR", main=cohort)
        abline(v=c(-cutoff$lfc, cutoff$lfc), h=-log10(cutoff$fdr), lty=2, col="#555555")
        legend("topright", c(paste("Up",sum(d$direction=="up")),paste("Down",sum(d$direction=="down"))),
               col=colors[c("up","down")], pch=16, bty="n", cex=.82)
    }
})

draw_vector(file.path(figdir, "four_cohort_directional_intersections"), 13, 8.2, function() {
    layout(matrix(1:4, ncol=2, byrow=TRUE), heights=c(2.7,1.3))
    for (d in c("up","down")) {
        a <- patterns[patterns$direction==d, ]
        a <- a[order(-a$count, -a$combination), ]
        if (d=="up") up_plot <- a else down_plot <- a
        par(mar=c(.5,5.6,3.1,1.0))
        top <- max(1,a$count)
        bar_centers <- as.numeric(barplot(a$count, plot=FALSE))
        x <- barplot(a$count, xlim=c(0, max(bar_centers)+.65), xaxs="i", ylim=c(0, top*1.15),
                     col=ifelse(a$combination==15, colors[d], "#7B8790"),
                     border=NA, xaxt="n", ylab="Genes", main=paste(toupper(d), "| Exact cohort combinations"))
        text(x, a$count, a$count, pos=3, cex=.62)
        if (d=="up") up_x <- x else down_x <- x
    }
    for (d in c("up","down")) {
        a <- if (d=="up") up_plot else down_plot
        x <- if (d=="up") up_x else down_x
        par(mar=c(2.3,5.6,.2,1))
        plot(NA, xlim=c(0, max(x)+.65), ylim=c(.55,4.45), xaxs="i", axes=FALSE,
             xlab="Exact membership", ylab="")
        axis(2, at=4:1, labels=cohorts, las=1, tick=FALSE, cex.axis=.76)
        for (i in seq_along(x)) {
            used <- which(as.integer(unlist(a[i, cohorts], use.names=FALSE))==1L)
            points(rep(x[i], 4), 4:1, pch=16, cex=.87, col="#E0E4E7")
            lines(rep(x[i], length(used)), 5-used, lwd=1.7, col=colors[d])
            points(rep(x[i], length(used)), 5-used, pch=16, cex=.87, col=colors[d])
        }
    }
})
cat("R 交集上调", sum(common$direction=="up"), "下调", sum(common$direction=="down"),
    "方向冲突", sum(profile$direction_conflict), "\n")
