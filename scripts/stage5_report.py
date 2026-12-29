"""以真实结果编写报告，验证并打包第五阶段审核材料。"""
import json
from collections import Counter
from hashlib import sha256
from io import BytesIO
from xml.etree import ElementTree as ET
from zipfile import ZipFile,ZIP_DEFLATED
from pypdf import PdfReader
from stage5_common import *

REP=ROOT/'reports'
def rd(n): return rows(OUT/(n+'.tsv'))
def js(n): return json.loads((OUT/(n+'.json')).read_bytes())
def fmt(x,n=3): return f'{float(x):.{n}f}'
def md(name,s): (REP/name).write_text(s.strip()+'\n',encoding='utf8')

def report():
    h=js('H1_transfer_model_lock'); gate=js('H1_outcome_access_gate')
    exp=js('external_expression_audit'); ep=js('GSE39582_endpoint_evidence')
    h2=js('cluster_lock'); transfer=js('H2_transfer_lock')
    c=rd('K_candidate_metrics'); stab=rd('K_stability')
    counts=Counter((int(r['K']),r['kind']) for r in stab)
    assert all(counts[k,'subsample']==50 and counts[k,'seed']==4 for k in PLAN['K'])
    assert all(r['label_mismatches']=='0' for r in rd('MLlib_roundtrip'))
    assert digest(OUT/'H1_transfer_model_lock.json')==gate['model_sha256']
    assert digest(LOCAL/'GSE39582_frozen_scores.tsv')==gate['score_sha256']
    assert len(h2['genes'])==202 and h2['n']==624 and not h2['os_read']
    auc=rd('H1_external_evaluation_status') if not ep['confirmed_OS'] else rd('H1_external_score')
    assert len(auc)==6
    k=h2['K']
    chosen=next((r for r in c if int(r['K'])==k),None)
    tests=rd('H2_clinical_tests') if k is not None else []
    assert all(None not in r and all(v is not None for v in r.values()) for r in tests)
    dims=rd('Spark_parquet_metadata')
    score=rows(LOCAL/'GSE39582_frozen_scores.tsv')
    counts_score=[dict(model=m,low=sum(r[m+'_group']=='Low' for r in score),
        high=sum(r[m+'_group']=='High' for r in score),n=len(score),TCGA_threshold=h['models'][m]['TCGA_median'],
        TCGA_apparent_C_index=h['models'][m]['apparent_TCGA_C_index']) for m in ('T-A','T-B')]
    save(OUT/'H1_external_frozen_group_counts.tsv',counts_score)
    sources=rd('TCGA_cluster_origin') if k is not None else []
    assoc=[r for r in tests if r['cohort']=='TCGA' and r['variable'] in ('project','center','plate','sequencing_center')]
    alines='\n'.join(f"| {r['variable']} | {r['n']} | {r['missing']} | {r['effect']} | {r['BH']} |" for r in assoc)
    h2rows='\n'.join(f"| {r['K']} | {fmt(r['silhouette'])} | {fmt(r['cost'],1)} | {float(r['min_fraction']):.1%} | {fmt(r['median_ARI'])} | {'是' if r['valid']=='1' else '否'} |" for r in c)
    labels='未出现符合两个稳定性门槛的 K。保留候选分型诊断，不生成确认性亚型。'
    survival='没有预设通过的分型，因此未做亚型生存分析。'
    migration='外部亚型迁移未执行，TCGA 无可锁定的稳定 K。'
    clusters=''
    if chosen:
        labels=f"依据预设规则锁定 K = {k}，轮廓系数为 {fmt(chosen['silhouette'])}，重抽样 ARI 中位数为 {fmt(chosen['median_ARI'])}。"
        clusters='TCGA 簇大小为 '+'、'.join(f"{r['n']} 人" for r in rd('K_cluster_sizes') if int(r['K'])==k)+'。'
        logrank=rd('H2_TCGA_logrank')[0]
        survival=f"TCGA 分型锁定后关联 {logrank['n']} 名有效 OS 患者，死亡 {logrank['events']} 例。全局 log-rank P 为 {float(logrank['global_logrank']):.5g}。KM、两两 BH 校正和探索性 Cox 结果另表保存。"
        if 'ARI' in transfer:
            sizes=rd('H2_external_cluster_sizes')
            migration=(f"使用 {len(transfer['features'])} 个共同基因，TCGA 单独拟合秩适配 PCA 和 KMeans。外部预测 {transfer['n_external']} 份肿瘤，各簇人数为 "
                       +'、'.join(z['n'] for z in sizes)+f"。适配模型与原主分型在 TCGA 上的 ARI 为 {fmt(transfer['ARI'])}。"
                       +("低于 0.70，本次外部标签仅供探索性分析。" if transfer['status']=='exploratory' else "达到预设一致性阈值；外部关系仍标记为跨平台适配表现。"))
    md('第五阶段主报告.md',f"""
# 第五阶段主报告

## H1 跨平台迁移

H1A 严格固定模型外部验证不可直接评估。当前没有独立双平台桥接数据支持将 GPL570 RMA/ComBat 表达映射到 TCGA TMM log2-CPM。H1B 沿用第四阶段锁定的九基因和十基因集合，在 590 名有效 OS 的 TCGA 患者上以秩正态表达重新拟合 T-A 和 T-B。冻结系数和 TCGA 中位阈值后，对 {len(score)} 份外部肿瘤评分。T-A 高风险 {counts_score[0]['high']} 人，T-B 高风险 {counts_score[1]['high']} 人。分位秩转换使用目标队列无标签分布，适用对象是整批队列，不支持单患者前瞻性推算。

GEO 记录 OS 月份和事件字段。该字段时钟起点未获原始资料确认。Marisa 等明确描述的是手术后 RFS。按阶段计划暂停正式外部 OS 评价，包括 1、3、5 年 IPCW AUC、C-index、KM 和风险评分 HR。缺失结果标为不可评价。原始 OS 观察值单独保留在本地，RFS/DFS 未替代 OS。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) · [原始研究](https://doi.org/10.1371/journal.pmed.1001453)

## H2 PySpark 分型

使用 TCGA 624 名原发肿瘤患者，含 34 名 OS 不完整患者。202 个候选基因均有唯一特征，表达无缺失或常量列。局部 Spark {h2['spark_version']} 运行于 {h2['master']}，驱动内存 {h2['driver_memory']}，Shuffle 分区 {h2['shuffle']}。实际执行 SQL 关联、患者去重、长宽转换、VectorAssembler、StandardScaler、PCA、KMeans、ClusteringEvaluator。Parquet 长表为 {dims[0]['rows']} 行，宽表为 {dims[1]['rows']} 行。Windows 本机缺少 Hadoop winutils，原生 MLlib 写出不可用，保存已拟合对象的精确参数和聚类中心。用导出参数独立复算五套分簇和训练成本，标签全部一致。该本地实验未测集群扩展或速度增益。

累计方差达到 80% 的主成分数超过上限。最终保留 {h2['PC']} 个 PC，累计解释 {h2['variance']:.2%}。每个 K 使用同一组患者 80% 子抽样 50 次，每次重新拟合标准化、PCA、KMeans，并在与主模型相同的全部 624 名患者上比较标签。PCA 二维图仅用于可视化。

| K | 轮廓系数 | 训练成本 | 最小簇比例 | 复抽样 ARI 中位数 | 达标 |
|---:|---:|---:|---:|---:|---|
{h2rows}

{labels} {clusters}

{survival}

{migration} 外部分簇的临床与技术特征见表。GSE39582 的亚型生存比较受相同 OS 起点条件约束，暂不进行。

| TCGA 来源或技术字段 | 有效 N | 缺失 N | Cramér V | BH P |
|---|---:|---:|---:|---:|
{alines}

在 TCGA，来源关联较弱，样本来源中心和测序板号经 BH 校正仍有关联。这使技术或机构差异成为亚型解释中的重要限制。TCGA 冻结病例记录中缺少可核实的系统性 MSI/MMR 状态。

## 证据结论

H1 证实跨平台表达匹配和无结局评分可以执行，外部预后区分能力仍不可评价。H2 的证据限于预设稳定性、TCGA 表达分簇及同队列关联，外部预测标签须结合 TCGA 适配 ARI 解释。本阶段保留所有实际对照，未做 LASSO-Cox、随机生存森林或最终比较。
""")
    raw=rd('GSE39582_outcome_audit')
    rawlines='\n'.join(f"| {r['category']} | {r['reason']} | {r['n']} |" for r in raw)
    md('第五阶段外部队列质量审核报告.md',f"""
# GSE39582 外部队列质量审核

585 列中有 566 份原发肿瘤和 19 份非肿瘤组织。肿瘤列均具有唯一 CIT 样本标识。依赖字段识别 17 份非肿瘤组织关联到肿瘤标识，未见肿瘤到肿瘤的显式依赖。585 列无完全相同的表达向量。对 TCGA 和三个 GEO 发现队列比较公开样本和患者标识，均无精确交集。不同研究的去标识编码不能用于排除未披露的同源病例，GSE74602 本身缺少患者映射。

原研究为法国多中心结肠癌手术病例，公开队列的肿瘤部分包括发现和验证病例；TCGA 则包含 COAD 和 READ。年龄中位数分别为 68.10 和 68.08 岁。阶段、TNM、部位、MMR、CIMP、CIN、突变、辅助化疗及提取批次按发布字段保留，缺失与频数见队列对照表。MMR 是发布的检测结果，未将缺失 MMR 当作 MSS/MSI。原论文主要报告 RFS，并给出自手术至首次复发的定义和五年截尾；没有将该起点套用到 GEO 的 OS 月数。

| 核查类型 | 状态 | 人数 |
|---|---|---:|
{rawlines}

原始 OS 事件列编码为 0 或 1，另有缺失。可读字段中 6 例月份为非正数、4 例缺失时间与事件，剩余 556 例仅通过数值审核。正式有效 OS 留空，因为未从 GEO/原始研究确认 OS 起点。[原始研究](https://doi.org/10.1371/journal.pmed.1001453) · [GEO 队列](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582)

GPL570 注释中的唯一 Entrez 优先，否则使用无歧义唯一符号，明确排除冲突探针、缺失探针与非有限值。多个有效探针逐样本取中位数。202 个共同 DEG 与两套迁移签名均有覆盖。详细探针排除原因、哈希和各字段汇总见结果表。
""")
    md('第五阶段敏感性分析报告.md',f"""
# 第五阶段敏感性分析

H1 的 5 年 IPCW AUC 及 1、3 年次要时点保留原定口径。正式外部结局门槛未通过，因此无 KM、IPCW、C-index 或终点变体数值。严格固定模型因缺独立桥接不可评估。迁移模型评分以各队列肿瘤基因平均百分位秩正态化为预设，未更换探针聚合、模型结构或阈值。

H2 使用 4 个附加 KMeans 随机种子，每个 K 另有 50 次独立患者子抽样。完整 ARI、每次保留的 PC 数、迭代数和各簇大小均保存。达到 5% 最小簇和 ARI 中位数 0.70 后，轮廓系数在最高值 0.01 以内者按稳定性排序，ARI 相差不超过 0.001 时取较小 K。{labels}

{migration}
""")
    md('第五阶段泄漏核查报告.md',f"""
# 第五阶段泄漏核查

- T-A、T-B 使用第四阶段具名配置的基因及 TCGA 590 名有效 OS 患者拟合。外部结局解析代码核对模型与标签无关评分已落盘，并记录 SHA-256。打包前再次计算模型和评分的 SHA-256，均与开门日志一致。
- 外部表达聚合仅查平台注释和数值完整性。目标队列用于基因内秩估计，已明确标记为队列级无标签适配。
- TCGA KMeans 训练仅使用 624 名原发肿瘤的表达。预设稳定性和轮廓系数选择完毕后才关联临床和生存，无结局参与标准化、PCA、重抽样和 K 的选择。
- 外部分型仅采用 TCGA 锁定的 K、TCGA 拟合参数和中心。外部 OS 评估仍锁闭。
- ZIP 不含病例标识、患者级临床或表达矩阵。局部模型锁、候选功效、最终标签和表达结果保存在项目内。后续模型开发须仅使用 TCGA，不能将本阶段外部信息反馈到参数选择。
""")
    tex=[r'\begin{tabular}{rrrrr}',r'\toprule',r'$K$ & Silhouette & Cost & Min. fraction & Median ARI \\',r'\midrule']
    tex += [' & '.join([r['K'],fmt(r['silhouette']),fmt(r['cost'],1),fmt(r['min_fraction']),fmt(r['median_ARI'])])+r' \\' for r in c]
    tex += [r'\bottomrule',r'\end{tabular}']
    (OUT/'paper_three_line_tables.tex').write_text('\n'.join(tex)+'\n',encoding='utf8')
    print('reports generated',k,transfer['status'])


if __name__ == "__main__":
    report()
