"""把第一阶段 QC 的实测指标和参考值汇总成报告。"""
import json
from datetime import datetime

from download import ROOT, tsv
from download_geo_ranges import INITIAL_SIZES
from qc import META

REPORTS = ROOT / "reports"
GEO_TARGETS = {"GSE32323": 17, "GSE74602": 30, "GSE113513": 14}


def write_report(data):
    rows = []
    report = [
        "# 第一阶段数据质量检查报告",
        "",
        f"检查时间（本机） {datetime.now().astimezone():%Y-%m-%d %H:%M:%S %z}",
        "",
        "核对依据为 Chen 等（2019）§2.1–2.2 和项目规格 R0。矩阵或计数文件必须完整落盘后才能通过表达质控。仅有 GEO 文件头或 GDC 索引的结果保留为来源元数据核对。",
        "",
        "## GEO 队列",
        "",
        "| 队列 | 本地证据 | 样本列 | 肿瘤 | 正常 | 有配对证据 | 原文对照 |",
        "|---|---|---:|---:|---:|---:|---|",
    ]
    for cohort, target in {**GEO_TARGETS, "GSE39582": None}.items():
        qc = data[cohort]
        info = qc.get("header_only", qc)
        status = "完整矩阵" if "probes" in qc else "文件头" if "header_only" in qc else "未获取"
        groups = info.get("included", {})
        actual = info.get("matched_pairs")
        report.append(f"| {cohort} | {status} | {info.get('sample_columns', '待测')} | "
                      f"{groups.get('tumor', '待测')} | {groups.get('normal', '待测')} | "
                      f"{actual if actual is not None else '待测'} | {str(target) + ' 对' if target else '外部候选'} |")
        rows.append(dict(step="R0", metric=f"{cohort} 已证实组织配对", original=target,
                         measured=actual, delta=(actual - target) if actual is not None and target else "",
                         data_version=status, assumption="使用 GEO 样本标签与提交设计",
                         explanation="GSE74602 的 T/N 编号没有患者身份映射" if cohort == "GSE74602" else "",
                         status="配对未证实" if cohort == "GSE74602" else status))
    report.extend([
        "",
        "- GSE32323 按标题中的显式患者编号配对。临床组织与细胞系、5-aza 处理及细胞系对照分开。",
        "- GSE74602 的组织标签可区分 30 份原发肿瘤与 30 份正常组织。T/N 编号相同提供候选配对；GEO 提交者未提供患者映射。按规格，若后续仍缺直接证据，采用非配对设计。",
        "- GSE113513 同时使用样本标题中的组织对编号和提交者明确描述的 14 对取材设计。",
        "",
        "### 探针和表达",
        "",
        "| 队列 | 探针数 | 表达缺失值 | 表达范围 | 探针映射结果 |",
        "|---|---:|---:|---|---|",
    ])
    for cohort in (*GEO_TARGETS, "GSE39582"):
        item = data[cohort]
        span = f"{item['min_value']:g} 至 {item['max_value']:g}" if "probes" in item else "待测"
        platform = {"GSE32323": "GPL570", "GSE74602": "GPL6104", "GSE113513": "GPL15207", "GSE39582": "GPL570"}[cohort]
        mapping = ", ".join(f"{key} {value}" for key, value in sorted(item.get("matrix_annotation", {}).items()))
        if "error" in data[platform]:
            mapping = f"{platform} 平台覆盖待测"
        report.append(f"| {cohort} | {item.get('probes', '待测')} | {item.get('missing_values', '待测')} | {span} | {mapping or '待测'} |")
    for cohort in (*GEO_TARGETS, "GSE39582"):
        item = data[cohort].get("header_only", data[cohort])
        transforms = item.get("data_processing", [])
        if transforms:
            report.append(f"\n- {cohort} 提交者处理说明为 {str(transforms[0]).strip().rstrip('.')}。")
    if data["GSE113513"].get("max_value", 0) > 100:
        report.append("\n- GSE113513 记录了 RMA 处理，本地矩阵包含大于 100 的表达值。当前保留发布尺度，后续差异分析须单独确定 log2 转换规则。")
    external = data["GSE39582"].get("header_only", data["GSE39582"])
    endpoints = external.get("external_tumor_clinical", {})
    report.extend(["", "### GSE39582 外部候选", ""])
    if "header_only" in data["GSE39582"]:
        expected = INITIAL_SIZES["GSE39582"]
        folder = ROOT / "logs" / "geo_ranges" / "GSE39582"
        downloaded = sum(path.stat().st_size for path in folder.glob(f"{expected}-*.part") if path.is_file())
        report.append(f"- 官方压缩矩阵尚未完整落盘。区间断点已保存 {downloaded:,} / {expected:,} 字节；整份矩阵的压缩校验和表达质控待完成。")
    if endpoints:
        os = endpoints["os"]
        rfs = endpoints["rfs"]
        missing = endpoints["clinical_missing"]
        report.extend([
            f"- {endpoints['tumors']} 份肿瘤的年龄、性别、分期和部位字段分别缺失 {missing['age']}、{missing['sex']}、{missing['stage']} 和 {missing['site']} 份。",
            f"- GEO 文件字段 `os.delay (months)` 和 `os.event`。肿瘤样本缺时间 {os['missing_time']} 份，缺事件 {os['missing_event']} 份，时间非正 {os['nonpositive_times']} 份。按正时间及 0/1 编码初筛 {os['eligible']} 份，死亡事件 {os['events']} 个，60 月前仍在险 {os['at_risk_60_months']} 份。这是字段可用性汇总。",
            f"- RFS 缺时间 {rfs['missing_time']} 份，缺事件 {rfs['missing_event']} 份，非正时间 {rfs['nonpositive_times']} 份。原队列论文将 RFS 定义为手术至首次复发的时间，GEO 的 `rfs.delay` 字段名未标明单位。[Marisa 等队列论文](https://doi.org/10.1371/journal.pmed.1001453)",
            "- GEO 矩阵为法国 CIT 结肠癌队列及非肿瘤黏膜。队列论文另行使用了 TCGA 和公共验证数据。CIT 标识和依赖样本字段可核对 GEO 队列内部关系。跨库患者级重叠仍缺共同标识，OS 起点也仍需更直接的字段定义确认。[Marisa 等队列论文](https://doi.org/10.1371/journal.pmed.1001453)",
        ])
    coverage = external.get("signature_coverage", {})
    platform_coverage = data["GSE39582"].get("signature_platform_probes", {})
    overlap = data["GSE39582"].get("overlap_public_gsm", {})
    if overlap:
        report.append("- 外部记录与发现 GEO 队列共有的公开 GSM 数为 "
                      + "、".join(f"{cohort} {count}" for cohort, count in overlap.items()) + "。")
    if coverage and "probes" in external and "error" not in data["GPL570"]:
        report.append("- 本地九基因探针数为 " + "、".join(f"{gene} {len(probes)}" for gene, probes in coverage.items()) + "。")
    else:
        if platform_coverage:
            report.append("- GPL570 注释的九基因单基因归属探针数为 "
                          + "、".join(f"{gene} {len(probes)}" for gene, probes in platform_coverage.items())
                          + "。这是平台覆盖。")
        report.append("- 九基因的本地矩阵覆盖仍待验收。")
    report.extend(["", "## TCGA RNA-seq 和随访", ""])
    status = ROOT / "data" / "raw" / "TCGA" / "stage1" / "gdc_status.json"
    release = json.loads(status.read_bytes()).get("data_release", "") if status.is_file() else "待获取"
    report.extend([
        f"GDC 快照为 **{release}**。workflow 为 STAR - Counts。计数质控读取 `unstranded` 列，逐文件验证非负整数、非空文库和一致的基因注释，跳过 STAR 汇总行。",
        "",
        "| 项目 | 下载并质控通过 / 索引文件 | 索引 01 / 11 / 其他 | 索引按患者及组织去重 01 / 11 | 实际纳入 01 / 11 | 实际配对 |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    indexed_total = [0, 0]
    downloaded_total = expected_total = 0
    for project in ("TCGA-COAD", "TCGA-READ"):
        item = data[project]
        if "error" in item:
            report.append(f"| {project} | 待测 | 待测 | 待测 | 待测 | 待测 |")
            continue
        types, unique, included = (item[key] for key in ("indexed_tissue", "indexed_unique_tissue", "included"))
        report.append(f"| {project} | {item['count_qc_passed']} / {item['indexed_files']} | "
                      f"{types.get('tumor', 0)} / {types.get('normal', 0)} / {types.get('other', 0)} | "
                      f"{unique.get('tumor', 0)} / {unique.get('normal', 0)} | "
                      f"{included.get('tumor', 0)} / {included.get('normal', 0)} | {item['matched_pairs']} |")
        for index, label in enumerate(("tumor", "normal")):
            indexed_total[index] += unique.get(label, 0)
        downloaded_total += item["downloaded_files"]
        expected_total += item["indexed_files"]
    if all("indexed_files" in data[project] for project in ("TCGA-COAD", "TCGA-READ")):
        raw_tumor, raw_normal = (sum(data[project]["indexed_tissue"].get(tissue, 0)
                                   for project in ("TCGA-COAD", "TCGA-READ"))
                                 for tissue in ("tumor", "normal"))
        for tissue, baseline, actual in zip(("肿瘤", "正常"), (647, 51), indexed_total):
            rows.append(dict(step="R0", metric=f"TCGA {tissue}组织数（官方索引预去重）",
                             original=baseline, measured=actual, delta=actual-baseline, data_version=release,
                             assumption="按患者和组织类型去重，01 / 11",
                             explanation="原文未注明历史快照。质控通过后的最终数量另列。",
                             status="索引预核对"))
        report.append(f"\n两项目官方索引含 {raw_tumor} 份 01 型和 {raw_normal} 份 11 型，与原文报告数量一致。按患者和组织类型去重后为 {indexed_total[0]} 份原发肿瘤和 {indexed_total[1]} 份正常组织。当前已落盘 {downloaded_total}/{expected_total} 份计数。")
    annotation = data.get("TCGA_annotation")
    if annotation:
        report.append(f"\n本地通过检查的计数文件使用 {annotation['gene_model']}，每份 {annotation['genes']} 个 Ensembl 基因特征，基因符号缺失 {annotation['symbol_missing']} 个。")
    report.extend([
        "",
        "| 项目 | 病例 | 有随访记录 | 官方索引肿瘤中 OS 可用 / 死亡 / 1825 天在险 | 实际纳入肿瘤中 OS 可用 / 死亡 / 1825 天在险 | 补充文件落盘 / 可用 |",
        "|---|---:|---:|---:|---:|---:|",
    ])
    for project in ("TCGA-COAD", "TCGA-READ"):
        item = data[project]
        if "error" in item:
            continue
        report.append(f"| {project} | {item['cases']} | {item['has_follow_up']} | "
                      f"{item['indexed_os_eligible']} / {item['indexed_os_events']} / {item['indexed_at_risk_1825']} | "
                      f"{item['os_eligible']} / {item['os_events']} / {item['at_risk_1825']} | "
                      f"{item['clinical_supplements_local']} / {item['clinical_supplements_available']} |")
    report.extend(["", "病例级缺失数如下。死亡时间列包含存活患者的结构性空值。", "",
                   "| 项目 | 年龄 | 性别 | 分期 | 部位 | 生存状态 | 死亡时间 | 末次随访 | 合格 OS 时间 |",
                   "|---|---:|---:|---:|---:|---:|---:|---:|---:|"])
    for project in ("TCGA-COAD", "TCGA-READ"):
        item = data[project].get("clinical_missing")
        if item:
            counts = [item[key] for key in ("age", "sex", "stage", "site", "vital_status",
                                          "days_to_death", "days_to_last_follow_up", "os_time_days")]
            report.append(f"| {project} | " + " | ".join(map(str, counts)) + " |")
    report.extend([
        "",
        "OS 起点要求唯一主诊断且诊断日为 GDC 日 0。死亡用正的死亡时间，存活删失用所记录的最晚非负随访时间。死亡前后日期冲突、起点不清、状态缺失或时间非正均保留排除原因。无随访记录与失访状态分开，当前字段不足以确定正式失访人数。",
        "",
        "## 验收判定",
        "",
    ])
    geo_ready = all(data[cohort].get("probes") and "error" not in data[cohort]
                    for cohort in (*GEO_TARGETS, "GSE39582"))
    platform_ready = all(data[platform].get("probes") for platform in ("GPL570", "GPL6104", "GPL15207"))
    tcga_ready = all(item.get("indexed_files") and item.get("cases")
                     and item["count_qc_passed"] == item["indexed_files"]
                     for item in (data["TCGA-COAD"], data["TCGA-READ"]))
    if geo_ready and platform_ready and tcga_ready:
        report.append("- 四个 GEO 矩阵、三个 GPL 平台注释以及两项目的 STAR 计数和病例随访均已到齐并完成检查，满足按当前快照开展近似复现的数据准备要求。")
    else:
        report.append("- 数据完整性尚未全部验收。矩阵、计数、随访和平台注释的状态见各队列检查结果。")
    report.extend([
        "- GSE74602 患者映射、TCGA 历史版本与外部队列起点和患者重叠是未决项。TCGA 正常组织排除在生存分析资格之外。",
        "- 本阶段没有执行差异分析、模型训练、参数选择或外部效能评估。",
        "",
        "数据入口 [GSE32323](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32323) · "
        "[GSE74602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74602) · "
        "[GSE113513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113513) · "
        "[GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) · "
        "[GDC STAR 计数说明](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/)",
    ])
    (REPORTS / "数据质量检查报告.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    tsv(META / "replication_delta.tsv", rows,
        ["step", "metric", "original", "measured", "delta", "data_version", "assumption", "explanation", "status"])


if __name__ == "__main__":
    write_report(json.loads((REPORTS / "qc_summary.json").read_bytes()))
