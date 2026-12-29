"""由 R4–R6 的真实结果生成阶段报告、三线表和累计复现对照。"""
import argparse
import json
from pathlib import Path

from stage3_sources import PLAN, ROOT, S2, locations, rows, write

REPO = ROOT / "reports"
DAVID_VERSION = "DAVID KB v2026_2 (2026-10-06); KEGG 119.0"
APP_CITATION = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4290687/"


def markdown(path, lines):
    path.write_text("\n".join(lines)+"\n",encoding="utf-8")


def val(x,digits=3):
    return f"{float(x):.{digits}f}" if x not in ("","NA",None) else "—"


def sig(x):
    return f"{float(x):.3g}" if x not in ("","NA",None) else "—"


def load(path):
    return json.loads(path.read_bytes())


def delta(main,target,comparison,network,auc):
    previous=rows(S2/"replication_delta.tsv")
    columns=list(previous[0])
    entries=[]

    def add(step,cohort,metric,original,actual,version,assumption,explanation,status):
        difference=actual-original if isinstance(original,(int,float)) and isinstance(actual,(int,float)) else ""
        entries.append(dict(step=step,cohort=cohort,metric=metric,original=original,measured=actual,
                            delta=difference,data_version=version,assumption=assumption,
                            explanation=explanation,status=status))

    for row in comparison:
        actual=(f"Count={row['main_count']}; EASE={row['main_p']}; BH={row['main_BH_FDR']}"
                if row["main_row_available"]=="1" else "未返回条目")
        add("R4",row["category"],row["term_id"],"原文报告该条目",actual,DAVID_VERSION,
            "202 DEG；DAVID 人体默认背景；GO DIRECT",
            "原文未公开可对照的逐条校正值，历史注释版本不明",row["status"])
    for name,original,observed in [
        ("interacting_nodes",70,network["interacting"]),("edges",170,network["edges"]),
        ("interacting_up",22,network["interacting_direction"]["up"]),
        ("interacting_down",48,network["interacting_direction"]["down"]),
        ("original_hub_overlap_Degree",10,len(network["original_in_degree"])),
        ("original_hub_overlap_MCC",10,len(network["original_in_mcc"])),
    ]:
        add("R5","STRING",name,original,observed,"STRING 12.0","functional ≥ 0.4；无额外节点",
            "输入集合与 STRING 版本不同；原文未指定 Top10 排名算法", "计数对照")
    for row in auc:
        old=float(row["original_auc"])
        actual=float(row["auc"]) if row["status"]=="ok" else ""
        add("R6","TCGA","AUC_"+row["symbol"],old,actual,"GDC 46.0 / GENCODE v36",
            "pROC；TMM log2-CPM；方向预设；患者级重抽样",
            "同队列表观组织区分；原文表达尺度细节未知",row["status"])
    write(target,previous+entries,columns)


def tex_escape(value):
    return str(value).replace("&",r"\&").replace("_",r"\_").replace("%",r"\%")


def paper_tables(main,comparisons,degree,mcc,auc_a,auc_b):
    def table(title,headers,records):
        cols="l"+"r"*(len(headers)-1)
        line_end=" "+chr(92)*2
        return "\n".join(["% "+title,r"\begin{tabular}{"+cols+"}",r"\toprule",
                          " & ".join(map(tex_escape,headers))+line_end,r"\midrule",
                          *(" & ".join(map(tex_escape,row))+line_end for row in records),
                          r"\bottomrule",r"\end{tabular}"])

    content=[
        "% Requires the booktabs package. Numeric output is rounded for display; see TSVs for full precision.",
        table("R4 reference terms",["Reference term","Count","EASE P","BH FDR","Sensitivity EASE P"],
              [(r["reference_term"],r["main_count"] or "--",sig(r["main_p"]),sig(r["main_BH_FDR"]),
                sig(r["sensitivity_p"])) for r in comparisons]),
        table("R5 top 10",["Position","Degree gene","Degree","MCC gene","MCC"],
              [(a["selection_order"],a["symbol"],a["score"],b["symbol"],b["score"]) for a,b in zip(degree,mcc)]),
    ]
    for group,data in (("A original hubs",auc_a),("B current Degree hubs",auc_b)):
        content.append(table(group,["Gene","AUC","Lower 95 CI","Upper 95 CI","Chen AUC"],
                             [(r["symbol"],val(r["auc"]),val(r["ci_lower"]),val(r["ci_upper"]),
                               val(r["original_auc"])) for r in data]))
    (main/"paper_three_line_tables.tex").write_text("\n\n".join(content)+"\n",encoding="utf-8")


def provenance(main,cyto):
    source=main/"sources"
    docs=[
        ("DAVID functional annotation","https://davidbioinformatics.nih.gov/documentation/tools/chartReport.html",DAVID_VERSION),
        ("DAVID current knowledgebase","https://davidbioinformatics.nih.gov/documentation/tools/kbUpdate.html",DAVID_VERSION),
        ("STRING API","https://version-12-0.string-db.org/help/api/","12.0"),
        ("cytoHubba App","https://apps.cytoscape.org/apps/cytohubba","0.1"),
        ("MCC definition",APP_CITATION,"Chin et al. 2014"),
        ("Cytoscape Desktop","https://cytoscape.org/download","3.10.5"),
        ("pROC","https://cran.r-project.org/package=pROC","1.19.1"),
    ]
    records=[]
    for name,url,version in docs:
        records.append(dict(source=name,url=url,version=version,utc="",method="",status="source_documentation",local=""))
    for path in sorted(source.glob("*.http.json")):
        item=load(path)
        records.append(dict(source=path.name.removesuffix(".http.json"),url=item["url"],
                            version="STRING 12.0" if "string-db.org" in item["url"] else DAVID_VERSION if "davidbioinformatics" in item["url"] else "",
                            utc=item.get("time_utc",item.get("accessed_utc","")),method=item.get("method","GET"),
                            status=str(item.get("status",item.get("http_status","")))+"/"+str(item.get("exit_code","")),
                            local="sources/"+path.name))
    write(main/"database_and_access_provenance.tsv",records,list(records[0]))


def report(run):
    main,sens=locations(run)
    root_prefix = ".." if run == "stage3" else "../.."
    root_link=f"{root_prefix}/results/replication/{run}"
    sens_link=f"{root_prefix}/results/sensitivity/{run}"
    common=rows(main/"common_DEG_locked.tsv")
    comparison=rows(main/"enrichment_original_comparison.tsv")
    enrich=load(main/"enrichment_summary.json")
    network=load(main/"network_summary.json")
    audited=load(main/"stage2_audit.json")
    report_dir = REPO if run == 'stage3' else REPO / run
    report_dir.mkdir(parents=True, exist_ok=True)
    cyto_path=main/"Cytoscape_execution.json"
    cyto=load(cyto_path) if cyto_path.is_file() else dict(session="",ranking="NetworkX 3.5",status="Cytoscape 会话尚未生成",cytohubba="未运行")
    audit=rows(main/"original_hubs_stage2_audit.tsv")
    hubs=rows(main/"original_hubs_network_comparison.tsv")
    degree=[r for r in rows(main/"STRING_Degree_rank.tsv") if r["top10"]=="1"]
    mcc=[r for r in rows(main/"STRING_MCC_rank.tsv") if r["top10"]=="1"]
    auc_a=rows(main/"ROC_A_original_hubs.tsv")
    auc_b=rows(main/"ROC_B_Degree_hubs.tsv")
    assert len(common)==202 and len(comparison)==7 and len(degree)==len(mcc)==len(auc_a)==len(auc_b)==10
    delta(main,main/"replication_delta.tsv",comparison,network,auc_a)
    paper_tables(main,comparison,degree,mcc,auc_a,auc_b)
    provenance(main,cyto)
    lines=[
        "# 第三阶段复现报告","",
        "R4–R6 使用阶段二已审核的 202 个四队列共同差异基因，其中 49 个上调、153 个下调。"
        "已核对 R 与 PySpark 的同向集合、808 条跨队列统计记录及阶段二输入哈希。"
        "原文 207 个共同 DEG 仅用于对照。[Chen 等原文](https://doi.org/10.1016/j.gene.2019.01.001)",
        "", "## 第二阶段补充核查","",
        f"GSE74602 GEO 发布标签与阶段二的 30 份肿瘤和 30 份正常一致，无可用患者配对映射。"
        f"发布值范围 {audited['scale_min']:.5g} 至 {audited['scale_max']:.5g}，包含 {audited['negative']:,} 个负值。"
        f"沿用 GeneSpring 发布工作尺度。将既有聚合矩阵的肿瘤均值减正常均值与保存系数逐行核对，"
        f"{audited['compared_features']:,} 个基因的最大绝对差为 {audited['max_abs_difference_vs_saved_GSE74602_coefficient']:.3g}。",
        "",
        "原文 10 个 Hub 基因中，CCL19、CXCL1、CXCL12、GNG4、INSL5、NMU、PYY 和 SST 进入锁定的共同 DEG。"
        "CXCL5 和 CXCL11 在四队列效应均为正，以下队列未达到严格效应阈值。",
        "", "| 基因 | GEO 队列 | 效应 | FDR |","|---|---|---:|---:|",
    ]
    for row in audit:
        if row["symbol"] in ("CXCL5","CXCL11") and row["passes_strict_effect"]=="0":
            lines.append(f"| {row['symbol']} | {row['cohort']} | {val(row['effect'])} | {sig(row['FDR'])} |")
    lines.extend(["",f"[原始标签核验]({root_link}/GSE74602_label_audit.tsv) · [原文 10 基因逐队列审计]({root_link}/original_hubs_stage2_audit.tsv)",
                  "", "## R4 功能富集","",
                  f"NIH DAVID 公开接口成功映射 {enrich['mapped']}/{enrich['input']} 个 Entrez ID。"
                  "主分析使用 DAVID 回报的 Homo sapiens 默认总体和 GO BP、CC、MF DIRECT 与 KEGG。"
                  "原文未指明 GO 子库，DIRECT 是预设重建口径。数据库版本取官方知识库发布页的 v2026_2，KEGG 为 119.0。"
                  "全表为设置 EASE ≤ 1、Count ≥ 1 后官方返回的有命中条目。"
                  "名义结果采用 EASE P < 0.05 且 Count > 2，校正结果采用 DAVID Benjamini 列 < 0.05 且 Count > 2。"
                  "同时保留 DAVID 另外提供的 FDR 和 Fisher 列。"
                  "默认背景以服务器的物种名和各库有效总体 PT 记录，接口未提供该默认总体逐基因清单。"
                  "[DAVID 版本](https://davidbioinformatics.nih.gov/documentation/tools/kbUpdate.html) · "
                  "[DAVID Chart 方法](https://davidbioinformatics.nih.gov/documentation/tools/chartReport.html)",
                  "", "| 注释库 | 返回条目 | 前景有效数 | 有效背景 | 名义命中 | BH 命中 |","|---|---:|---:|---:|---:|---:|"])
    for row in enrich["categories"]:
        lines.append(f"| {row['category']} | {row['returned_terms']:,} | {row['query_annotated']} | "
                     f"{row['effective_background']:,} | {row['nominal_hits']} | {row['BH_hits']} |")
    lines.extend(["","| 原文重点条目 | Count | EASE P | BH FDR | 对照判定 |","|---|---:|---:|---:|---|"])
    judgments=dict(BH_and_nominal_support="名义和 BH 均支持",nominal_only_partial_support="仅名义支持",
                   not_reproduced="未重现")
    for row in comparison:
        result=judgments[row["status"]] if row["main_row_available"]=="1" else "本次未返回"
        lines.append(f"| {row['reference_term']} | {row['main_count'] or '—'} | {sig(row['main_p'])} | "
                     f"{sig(row['main_BH_FDR'])} | {result} |")
    lines.extend(["",
                  "原文重点条目中，细胞外基质组织和解体仅达到名义阈值。"
                  "DAVID 的 GO CC extracellular matrix（GO:0031012）及 GO MF extracellular matrix structural constituent（GO:0005201）为不同条目，其结果见全表。",
                  "",f"[DAVID 全表]({root_link}/DAVID_GO_KEGG_full.tsv) · [重点条目与基因]({root_link}/enrichment_original_comparison.tsv) · "
                  f"[四面板 PDF]({root_link}/figures/R4_GO_KEGG.pdf) · [四面板 SVG]({root_link}/figures/R4_GO_KEGG.svg)",
                  "", "## R5 STRING 和 Hub 排名","",
                  f"STRING 12.0 发布的人体 functional 网络使用 combined score ≥ 0.4，未添加邻居。"
                  f"202 个输入中 {network['mapped']} 个匹配，{network['interacting']} 个有边，"
                  f"{network['mapped_isolates']} 个匹配后孤立，GBA3 未匹配。边表保留 "
                  "neighborhood、fusion、phylogenetic profile、coexpression、experimental、database 和 text mining 七类分数。"
                  "该网络包含功能关联，因此不能将每条边解释为直接物理结合。[STRING API](https://version-12-0.string-db.org/help/api/)",
                  "", "| 指标 | 原文 | 实测 | 差值 |", "|---|---:|---:|---:|"])
    for label,old,value in [("有相互作用的节点",70,network["interacting"]),("边",170,network["edges"]),
                            ("有相互作用的上调节点",22,network["interacting_direction"]["up"]),
                            ("有相互作用的下调节点",48,network["interacting_direction"]["down"])]:
        lines.append(f"| {label} | {old} | {value} | {value-old:+d} |")
    lines.extend(["",
                  f"Degree 主方案与原文 Top10 重合 {len(network['original_in_degree'])}/10（"
                  f"{'、'.join(network['original_in_degree'])}），MCC 与原文重合 {len(network['original_in_mcc'])}/10（"
                  f"{'、'.join(network['original_in_mcc'])}）。Degree 和 MCC 共有 {len(network['degree_mcc_common'])}/10。"
                  "论文未说明 cytoHubba 算法，本项目预设上述两种算法。同分保留共享名次，以基因符号升序决定 Top10 顺序。"
                  "Hub 排名的候选为有边节点；匹配后孤立及未匹配项单独标记。",
                  "",f"Cytoscape 执行情况为 {cyto['status']}。排名实现为 {cyto['ranking']}。cytoHubba 运行情况为 {cyto['cytohubba']}。",
                  "MCC 定义为包含该节点的极大团对 (团大小−1)! 求和。[Chin 等 MCC 方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC4290687/)",
                  "", "| 原文基因 | 当前网络状态 | Degree 顺序 | MCC 顺序 |","|---|---|---:|---:|"])
    for row in hubs:
        state="锁定 DEG 未纳入" if row["status"]=="not_in_locked_DEG" else "有相互作用" if row["status"]=="interacting" else row["status"]
        lines.append(f"| {row['symbol']} | {state} | {row['degree_rank'] or '—'} | {row['MCC_rank'] or '—'} |")
    if cyto.get("session"):
        lines.extend(["", f"[Cytoscape 会话]({root_link}/{cyto['session']})"])
    lines.extend(["",f"[节点]({root_link}/STRING_nodes.tsv) · [边]({root_link}/STRING_edges.tsv) · "
                  f"[Degree]({root_link}/STRING_Degree_rank.tsv) · [MCC]({root_link}/STRING_MCC_rank.tsv) · "
                  f"[完整网络 PDF]({root_link}/figures/R5_STRING_full_network.pdf) · "
                  f"[Top10 子网 PDF]({root_link}/figures/R5_Degree_Top10_network.pdf)",
                  "", "## R6 TCGA 单基因诊断 ROC","",
                  "分析含 624 份肿瘤、51 份正常组织、625 位患者。采用阶段二主方案保存的 TMM 因子乘过滤后文库大小，"
                  "用 edgeR 计算 log2-CPM，prior.count=1。A 组方向取三个 GEO 的一致效应符号，"
                  "B 组取四队列同向 DEG 方向，两组重合项方向一致。pROC 的 direction 在计算前固定。"
                  "患者级百分位 bootstrap 使用随机种子 2019，分层为肿瘤单样本 574、正常单样本 1、"
                  "配对患者 50，同一患者的两种组织在每次重抽样中一起进入，共 1,000 次。",
                  "",
                  "TCGA 已参与差异基因筛选，所得 AUC 是同队列肿瘤与正常组织的表观区分性能，"
                  "适用范围限于该队列组织对比。Bootstrap 区间以既有筛选、方向和表达标准化为条件。",
                  "", "| A 组基因 | AUC | 95% CI | 原文 AUC | 差值 |","|---|---:|---:|---:|---:|"])
    for row in auc_a:
        interval=f"{val(row['ci_lower'])}–{val(row['ci_upper'])}" if row["status"]=="ok" else "—"
        difference=f"{float(row['auc_delta']):+.4f}" if row["status"]=="ok" else "—"
        lines.append(f"| {row['symbol']} | {val(row['auc'])} | {interval} | {val(row['original_auc'])} | {difference} |")
    lines.extend(["","| B 组基因（Degree 顺序） | AUC | 95% CI |","|---|---:|---:|"])
    for row in auc_b:
        lines.append(f"| {row['symbol']} | {val(row['auc'])} | {val(row['ci_lower'])}–{val(row['ci_upper'])} |")
    lines.extend(["",f"[A 组结果]({root_link}/ROC_A_original_hubs.tsv) · [B 组结果]({root_link}/ROC_B_Degree_hubs.tsv) · "
                  f"[A 组 ROC PDF]({root_link}/figures/R6_ROC_A_original.pdf) · [B 组 ROC PDF]({root_link}/figures/R6_ROC_B_Degree.pdf)",
                  "", "## 审核入口","",
                  f"[累计原文对照表]({root_link}/replication_delta.tsv) · [三线表 LaTeX]({root_link}/paper_three_line_tables.tex) · "
                  f"[来源和访问日志索引]({root_link}/database_and_access_provenance.tsv) · [敏感性分析](第三阶段敏感性分析报告.md) · "
                  "[重跑说明](../README.md)"])
    markdown(report_dir/"第三阶段复现报告.md",lines)

    p=rows(main/"DAVID_GO_KEGG_full.tsv")
    alternate=sens/("DAVID_custom_GO_KEGG_full.tsv" if enrich["sensitivity"]=="DAVID_EASE" else "Enrichr_four_cohort_full_enrichment.tsv")
    secondary=rows(alternate)
    primary_categories=enrich["categories"]
    alt_categories={c["category"]:c for c in enrich["sensitivity_categories"]}
    notes=["# 第三阶段敏感性分析报告","",
           f"背景候选集包含四个发现队列均接受映射且实际受检的 {len(rows(main/'four_cohort_tested_background.tsv')):,} 个基因。"]
    if enrich["sensitivity"]=="DAVID_EASE":
        notes.append(f"DAVID 成功映射背景 {enrich['background_mapped']:,}/{enrich['background_submitted']:,} 个 ID。"
                     "使用与主分析相同的 202 个前景、DAVID 版本及四个注释库，只改变背景。")
    else:
        notes.append("自定义背景使用 Enrichr 固定库的单侧超几何检验。配套的同工具默认注释背景结果可在敏感性目录比较。")
    notes.extend(["","| 注释库 | 主背景 | 共同受检有效背景 | 名义命中 主/敏感 | BH 命中 主/敏感 | BH 共同条目 |",
                  "|---|---:|---:|---:|---:|---:|"])
    for c in primary_categories:
        tag=c["category"]
        a=alt_categories[tag]
        overlap={r["term_id"] for r in p if r["category"]==tag and r["BH_pass"]=="1"} & {r["term_id"] for r in secondary if r["category"]==tag and r["BH_pass"]=="1"}
        notes.append(f"| {tag} | {c['effective_background']:,} | {a['effective_background']:,} | "
                     f"{c['nominal_hits']}/{a['nominal_hits']} | {c['BH_hits']}/{a['BH_hits']} | {len(overlap)} |")
    notes.extend(["","| 原文重点条目 | 主 EASE P | 敏感 P | 敏感 BH FDR |","|---|---:|---:|---:|"])
    for row in comparison:
        notes.append(f"| {row['reference_term']} | {sig(row['main_p'])} | {sig(row['sensitivity_p'])} | {sig(row['sensitivity_BH_FDR'])} |")
    notes.extend(["",f"[敏感性完整富集表]({sens_link}/{alternate.name}) · "
                  f"[共同受检背景名单]({root_link}/four_cohort_tested_background.tsv)","",
                  "## Hub 算法敏感性","",
                  f"Degree 和 MCC Top10 的共同成员为 {'、'.join(network['degree_mcc_common'])}，"
                  f"共 {len(network['degree_mcc_common'])}/10。MCC 对极大团加权，同一网络上的排序会随拓扑指标而变化。",
                  "",f"[两种排名及原文对照]({root_link}/original_hubs_network_comparison.tsv)"])
    markdown(report_dir/"第三阶段敏感性分析报告.md",notes)
    print("第三阶段报告、三线表及累计对照表已生成")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",default="stage3",nargs="?")
    report(parser.parse_args().run)


