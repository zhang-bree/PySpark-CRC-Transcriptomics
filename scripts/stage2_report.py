"""用实测结果重建第二阶段的全部报告与原文对照表。"""
import argparse
import json
from collections import Counter

import numpy as np

from download import ROOT, tsv
from stage2_prepare import read_tsv

PLAN = json.loads((ROOT/"scripts"/"stage2_plan.json").read_text(encoding="utf-8"))
COHORTS = tuple(PLAN["geo"]) + ("TCGA",)
METRICS = ("up", "down", "total")


def counts(rows):
    found = Counter(row["direction"] for row in rows)
    return dict(up=found["up"], down=found["down"], total=found["up"]+found["down"])


def show(x):
    return f"{x['total']:,}（{x['up']:,} 上、{x['down']:,} 下）"


def pct(value, total):
    return f"{value / total:.2%}" if total else "NA"


def md(path, lines):
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")


def delta_report(results, observed, manifest):
    release = {r["accession"]:r["release"] for r in manifest if r["cohort"].startswith("GSE")}
    release["TCGA"] = next(r["release"] for r in manifest if r["accession"]=="status")
    release["common"] = "见四队列各自快照"
    assumptions = dict(GSE32323="配对，发布 log2，Entrez 探针中位数",
                       GSE74602="非配对，发布的有符号尺度，Entrez 探针中位数",
                       GSE113513="配对，发布信号先 log2，Entrez 探针中位数",
                       TCGA="GENCODE v36、624/51、filterByExpr、TMM、组别 GLM-LRT",
                       common="规范注释符号，排除重复和冲突，分方向取四队列交集")
    reasons = dict(
        GSE32323="原文未充分描述配对实现、探针聚合和注释版本",
        GSE74602="患者映射缺失，采用非配对；提交者未给转换公式，历史处理参数不明",
        GSE113513="原文未注明发布强度的 log2 转换及历史注释；本次使用配对和显式转换",
        TCGA="原文历史快照和 edgeR 细节不明；当前按患者组织去重，详见敏感性报告",
        common="受四队列上游结果、平台覆盖及注释影响；原文完整名单不可对照",
    )
    rows = []
    for cohort in (*COHORTS, "common"):
        reference = PLAN["reference_only"][cohort]
        reference = {**reference, "total":reference["up"]+reference["down"]}
        for metric in METRICS:
            value = observed[cohort][metric]
            rows.append(dict(step="R3" if cohort=="common" else "R2" if cohort=="TCGA" else "R1",
                             cohort=cohort, metric=metric, original=reference[metric], measured=value,
                             delta=value-reference[metric], data_version=release[cohort],
                             assumption=assumptions[cohort], explanation=reasons[cohort],
                             status="数量相同" if value==reference[metric] else "数量有偏差"))
    tsv(results/"replication_delta.tsv", rows, list(rows[0]))
    return rows


def write_qc(reports, results, run):
    qc = results/"qc"
    rel = f"../results/replication/{run}"
    lines = ["# 第二阶段预处理与质量控制报告", "",
             "RNA-seq 和芯片在各自的尺度上处理。原始源文件使用阶段一留存的官方快照，低表达过滤与探针排除均有审计。", ""]
    notes = {
        "GSE32323":"Series 研究设计明确说明 RMA 输出已经做 log2。保留发布值，仅纳入 17 对临床组织，排除 10 个细胞系或处理样本。",
        "GSE74602":"GEO 提交者说明使用 GeneSpring 做分位数归一化，未明确发布值的 log 底数或平移公式。矩阵含负值且整体接近零中心，直接在发布尺度拟合。该队列的 log2FC 字段表示工作尺度的组间差，倍数解释依赖提交尺度。T/N 编号缺患者映射，采用非配对拟合。[GSE74602 系列记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74602)",
        "GSE113513":"提交记录描述 RMA 和全局缩放，样本数据表将 VALUE 标为 RMA signal intensity。发布矩阵全为正，分位数和右尾跨多个数量级，符合线性信号强度的数值特征。对发布值一次 log2，不加伪计数，然后按基因取探针中位数。提交说明不足以恢复软件的完整处理顺序。[GSE113513 系列记录](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113513)",
    }
    for row in read_tsv(qc/"GEO_preprocessing.tsv"):
        c = row["cohort"]
        summary = [q for q in read_tsv(qc/f"{c}_quantiles.tsv") if q["sample_id"]=="ALL"]
        lines.extend([f"## {c} · {row['platform']}", "", notes[c], "",
                      f"纳入肿瘤 {row['tumor']}、正常 {row['normal']}，确证配对 {row['pairs']}。"
                      f" 输入 {int(row['probes']):,} 探针，保留 {int(row['mapped_probes']):,}，"
                      f"排除歧义 {row['ambiguous']}、无法映射 {row['unmapped']}，"
                      f"损失率 {pct(int(row['probes'])-int(row['mapped_probes']),int(row['probes']))}。"
                      f" 聚合得 {int(row['genes']):,} 个 Entrez 基因，{int(row['multiple_probe_genes']):,} 个由多探针聚合。"
                      f" 聚合后符号冲突 {row['conflicting_gene_symbols']} 个，其 limma 结果保留，交集映射时排除。","",
                      "| 尺度 | 最小 | Q01 | Q25 | 中位数 | Q75 | Q95 | Q99 | 最大 | 负值 | 零值 | 缺失 |",
                      "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"])
        for q in summary:
            labels = ("min","q01","q25","median","q75","q95","q99","max")
            values = [f"{float(q[key]):.5g}" for key in labels] + [q[key] for key in ("neg","zero","missing")]
            lines.append(f"| {q['stage']} | "+" | ".join(values)+" |")
        lines.extend(["", f"[逐样本分位数]({rel}/qc/{c}_quantiles.tsv) · "
                      f"[探针审计]({rel}/qc/{c}_probe_mapping.tsv) · "
                      f"[箱线图 PDF]({rel}/figures/{c}_boxplot.pdf) · [箱线图 SVG]({rel}/figures/{c}_boxplot.svg)", ""])
    lines.extend(["## TCGA-COAD 与 TCGA-READ","",
                  "GDC Data Release 46.0，GENCODE v36。输入 60,660 个 Ensembl 特征的 STAR unstranded 整数计数，跳过四个 STAR 汇总行。逐文件验证基因顺序和计数总和。排除 3 份其他组织。主分析排除 23 份患者内重复原发瘤文库。", "",
                  "| 模型 | 肿瘤 | 正常 | 过滤特征 | 检验特征 | 共同离散度 | TMM 因子范围 | 原始文库大小范围 |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|"])
    for row in read_tsv(qc/"TCGA_preprocessing.tsv"):
        lines.append(f"| {row['model']} | {row['tumor']} | {row['normal']} | {int(row['filtered']):,} | "
                     f"{int(row['tested']):,} | {float(row['common_dispersion']):.5g} | "
                     f"{float(row['min_TMM']):.4g}–{float(row['max_TMM']):.4g} | "
                     f"{int(row['min_raw_library']):,}–{int(row['max_raw_library']):,} |")
    lines.extend(["", "各模型按其设计运行 filterByExpr。过滤后重算文库大小，再做 TMM、离散度估计和差异检验。低表达行仍保留，tested=0 且效应、P、FDR 记 NA。",
                  "", f"[TCGA 主方案各文库 TMM]({rel}/qc/TCGA_dedup_LRT_libraries.tsv) · "
                  f"[全部 TCGA 模型质控]({rel}/qc/TCGA_preprocessing.tsv) · [R 会话]({rel}/qc/R_sessionInfo.txt)"])
    md(reports/"第二阶段预处理与质量控制报告.md", lines)


def significant(rows, key):
    return {(row[key], row["direction"]) for row in rows if row["direction"] in {"up","down"}}


def sensitivity(reports, main_rows, common, sens, run):
    definitions = [
        ("GSE32323","GSE32323_unpaired","只移除患者阻断"),
        ("GSE113513","GSE113513_unpaired","保留 log2 和聚合，只移除患者阻断"),
        ("TCGA","TCGA_all_libraries_LRT","647 肿瘤、51 正常；纳入 23 份重复原发瘤文库，沿用主方案模型"),
        ("TCGA","TCGA_dedup_project_QL","624 肿瘤、51 正常；加入 project 协变量及 QL F 检验"),
    ]
    lines = ["# 第二阶段敏感性分析报告","",
             "变体在拟合前确定。TCGA 647/51 变体含同患者重复文库，用于估计去重对结果的影响。","",
             "| 变体 | 主分析 DEG | 变体 DEG | 共有方向键 | 仅主分析 | 仅变体 | 两边均显著但反向 | Jaccard | 共有受检特征 | log2FC 绝对差中位数 |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    descriptions=[]
    for cohort,tag,description in definitions:
        prior, alt = main_rows[cohort], read_tsv(sens/f"{tag}_DE.tsv")
        a,b = significant(prior,"feature_id"), significant(alt,"feature_id")
        left,right = {x["feature_id"]:x for x in prior}, {x["feature_id"]:x for x in alt}
        assert left.keys()==right.keys()
        overlap=[k for k in left if left[k]["tested"]==right[k]["tested"]=="1"]
        effects=[abs(float(left[k]["log2FC"])-float(right[k]["log2FC"])) for k in overlap]
        changed=sorted({k for k,_ in a^b})
        flips=sum(left[k]["direction"] in {"up","down"} and right[k]["direction"] in {"up","down"} for k in changed)
        lines.append(f"| {tag} | {show(counts(prior))} | {show(counts(alt))} | {len(a&b):,} | "
                     f"{len(a-b):,} | {len(b-a):,} | {flips:,} | {pct(len(a&b),len(a|b))} | "
                     f"{len(overlap):,} | {np.median(effects):.5g} |")
        descriptions.append(f"- {tag}。{description}。 [完整结果](../results/sensitivity/{run}/{tag}_DE.tsv)")
        records=[dict(feature_id=k, symbol=left[k]["symbol"], main_direction=left[k]["direction"],
                      alternative_direction=right[k]["direction"], main_log2FC=left[k]["log2FC"],
                      alternative_log2FC=right[k]["log2FC"], main_FDR=left[k]["FDR"], alternative_FDR=right[k]["FDR"])
                 for k in changed]
        tsv(sens/f"{tag}_DE_changes.tsv",records,["feature_id","symbol","main_direction","alternative_direction",
                                                "main_log2FC","alternative_log2FC","main_FDR","alternative_FDR"])
    lines.extend(["",*descriptions,"","## TCGA 变体对四队列同向交集的影响","",
                  "| TCGA 方案 | 共同上调 | 共同下调 | 与主交集相同方向键 | 主交集独有 | 变体独有 |",
                  "|---|---:|---:|---:|---:|---:|"])
    a = significant(common,"canonical_symbol")
    for tag in ("all_libraries_LRT","dedup_project_QL"):
        rows=read_tsv(sens/f"common_with_TCGA_{tag}.tsv")
        b=significant(rows,"canonical_symbol")
        found=counts(rows)
        lines.append(f"| {tag} | {found['up']} | {found['down']} | {len(a&b)} | {len(a-b)} | {len(b-a)} |")
    lines.extend(["","project 与准似然检验在同一变体中同时改变，表中差值对应联合改变。647/51 变体只改变文库纳入规则。"])
    md(reports/"第二阶段敏感性分析报告.md", lines)


def consistency(reports, results, spark, run):
    profile = read_tsv(results/"intersection_R"/"coverage_and_direction.tsv")
    conflict = sum(p["direction_conflict"]=="1" for p in profile)
    qualified = sum(p["tested_cohorts"]=="4" for p in profile)
    missing = sum(p["available_cohorts"]!="4" for p in profile)
    untested = sum(any(p[c]=="untested" for c in COHORTS) for p in profile)
    lines = ["# R 与 PySpark 一致性报告", "",
             "R 从四个统计表独立统一基因键，用集合取交。Spark SQL 独立构造规范符号、识别重复和 Entrez 冲突、重判方向，再以四个不同队列均命中计算同向交集。两端使用同一锁定规则和统计输入。",
             "", "| 对照对象 | R 行数 | Spark 行数 | 仅 R | 仅 Spark |","|---|---:|---:|---:|---:|"]
    comparisons = [("intersection_parity","共同基因与方向"),("harmonization_parity","所有特征的映射状态及方向"),
                   ("accepted_symbol_parity","已接受的特征和规范符号")]
    for key,label in comparisons:
        item=spark[key]
        assert item["R_only"]==item["Spark_only"]==0
        lines.append(f"| {label} | {item['R']:,} | {item['PySpark']:,} | {item['R_only']} | {item['Spark_only']} |")
    lines.extend(["",f"并集有 {len(profile):,} 个规范符号，四队列皆受检 {qualified:,} 个，"
                  f"至少缺一个队列有效映射 {missing:,} 个，已映射但至少一队列过滤未检验 {untested:,} 个，"
                  f"在不同队列同时出现显著上调和显著下调 {conflict:,} 个。缺测与未检验可重叠。",
                  "注释的原始 Entrez 或 Ensembl 标识随统计表保留。历史别名未推断。同队列重复符号全部排除。"
                  "同一 GEO 符号对应不同 Entrez 时，排除该符号的跨队列映射。",
                  "", "| 队列 | 映射通过 | 重复符号行 | 跨 GEO Entrez 冲突行 | 其他无效映射行 |",
                  "|---|---:|---:|---:|---:|"])
    for c in COHORTS:
        status=Counter({r["harmonization_status"]:r["count"] for r in spark["mapping_status"] if r["cohort"]==c})
        valid=status.pop("accepted",0)
        dup=status.pop("duplicate_symbol_in_cohort",0)
        disagree=status.pop("conflicting_GEO_entrez",0)
        lines.append(f"| {c} | {valid:,} | {dup:,} | {disagree:,} | {sum(status.values()):,} |")
    lines.extend(["", "## Spark 数据整合", "",
                  "| 队列 | 样本 | 特征 | 表达行 | 样本键未匹配 | 特征键未匹配 | 分片 |",
                  "|---|---:|---:|---:|---:|---:|---:|"])
    for c,item in spark["expression"].items():
        lines.append(f"| {c} | {item['samples']:,} | {item['features']:,} | {item['rows']:,} | "
                     f"{item['sample_unmatched']} | {item['feature_unmatched']} | {item['files']} |")
    j=spark["TCGA_clinical_sample_join"]
    lines.extend(["",f"临床索引含 {spark['clinical_rows']} 个患者。TCGA 样本左关联 {j['left_rows']} 行，输出 {j['output_rows']} 行，"
                  f"未匹配 {j['unmatched']} 行，项目字段冲突 {j['project_mismatch']} 行。按队列分开保存表达，RNA-seq 保持 int32，芯片使用浮点数。",
                  f"Spark {spark['spark']}，单机 {spark['master']}，shuffle 分区 {spark['shuffle_partitions']}。"
                  f"启动 {spark['startup_seconds']:.2f} 秒，映射与两端核对 {spark['intersection_seconds']:.2f} 秒，"
                  f"从启动后到整合完成 {spark['total_work_seconds']:.2f} 秒。时长含文件读写和一致性核对。",
                  "Windows Hadoop 缺少 winutils，Spark 完成关系计算和表达行展开，PyArrow 将 Spark Arrow 输出分片保存为 Parquet。",
                  "",f"[Spark 审计 JSON](../results/replication/{run}/intersection_PySpark/spark_audit.json) · "
                  f"[交集双向差集](../results/replication/{run}/intersection_PySpark/intersection_symmetric_difference.tsv)"])
    md(reports/"第二阶段R与PySpark一致性报告.md",lines)


def main(run):
    results = ROOT/"results"/"replication"/run
    sens = ROOT/"results"/"sensitivity"/run
    reports = ROOT/"reports"
    native = {c:read_tsv(results/f"{c}_DE.tsv") for c in COHORTS}
    common = read_tsv(results/"intersection_R"/"common_all.tsv")
    spark = json.loads((results/"intersection_PySpark"/"spark_audit.json").read_bytes())
    assert significant(common,"canonical_symbol")==significant(
        read_tsv(results/"intersection_PySpark"/"common_all.tsv"),"canonical_symbol")
    observed = {**{c:counts(v) for c,v in native.items()},"common":counts(common)}
    rows = delta_report(results,observed,read_tsv(ROOT/"data"/"metadata"/"manifest.tsv"))
    write_qc(reports,results,run)
    sensitivity(reports,native,common,sens,run)
    consistency(reports,results,spark,run)
    rel = f"../results/replication/{run}"
    lines = [
        "# 第二阶段复现报告","",
        "本阶段完成 R1 芯片差异、R2 RNA-seq 差异、R3 同向交集以及 PySpark 的样本、表达、基因和临床索引整合。数据采用阶段一核验的官方快照。GSE39582 保持独立隔离。[Chen 等原文](https://doi.org/10.1016/j.gene.2019.01.001)",
        "",
        "| 队列 | 主分析 | 实测总数（方向） | 原文总数（方向） | 总数差 |",
        "|---|---|---:|---:|---:|",
    ]
    designs = {"GSE32323":"17 对，配对 limma", "GSE74602":"30/30，非配对 limma",
               "GSE113513":"14 对，log2 后配对 limma", "TCGA":"624/51，去重后 edgeR GLM-LRT",
               "common":"四队列同向交集"}
    for c in (*COHORTS,"common"):
        base={r["metric"]:r["original"] for r in rows if r["cohort"]==c}
        lines.append(f"| {c} | {designs[c]} | {show(observed[c])} | {show(base)} | {observed[c]['total']-base['total']:+,} |")
    lines.extend(["",
                  "GEO 使用 BH FDR < 0.05 且 |log2FC| > 1，TCGA 使用 BH FDR < 0.01 且 |log2FC| > 2；对比均为肿瘤减正常。使用严格不等式。仅 GSE113513 依据发布尺度转换 log2。",
                  "原文未公开完整历史下载版本、探针处理配置和 207 个基因全名单。本次以 R 4.5.2、limma 3.66.0、edgeR 4.8.2 和 GDC 46.0 执行近似复现，原文数字只用作数量对照。","",
                  "## 产物","",
                  "- 全量差异统计表 "+" · ".join(f"[{c}]({rel}/{c}_DE.tsv)" for c in COHORTS),
                  f"- 共同差异基因 [上调]({rel}/intersection_R/common_up.tsv) · [下调]({rel}/intersection_R/common_down.tsv) · [全部]({rel}/intersection_R/common_all.tsv) · [四队列统计量]({rel}/intersection_R/common_per_cohort_statistics.tsv)",
                  f"- 矢量图 [火山图 PDF]({rel}/figures/four_cohort_volcano.pdf) · [火山图 SVG]({rel}/figures/four_cohort_volcano.svg) · [交集图 PDF]({rel}/figures/four_cohort_directional_intersections.pdf) · [交集图 SVG]({rel}/figures/four_cohort_directional_intersections.svg)",
                  f"- [原文与实测对照表]({rel}/replication_delta.tsv) · [预处理与质量控制](第二阶段预处理与质量控制报告.md) · [敏感性分析](第二阶段敏感性分析报告.md) · [R 与 PySpark 一致性](第二阶段R与PySpark一致性报告.md)",
                  f"- [R 差异分析日志](../logs/{run}_R_de.log) · [R 交集日志](../logs/{run}_R_intersection.log) · [Spark 日志](../logs/{run}_spark.log) · [锁定方案](../scripts/stage2_plan.json)",
                  "", "执行范围到 R3 和本次 Spark 整合为止。"])
    md(reports/"第二阶段复现报告.md",lines)
    print("第二阶段报告已生成；R 和 Spark 的共同基因及方向一致。")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    main(parser.parse_args().run)
