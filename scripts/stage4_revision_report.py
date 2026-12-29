"""从修正的实测结果生成报告、对照表及完整性审核包。"""
import hashlib
import json
import re
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
from xml.etree import ElementTree
from pypdf import PdfReader
from stage3_sources import ROOT, rows, write

out=ROOT/'results/replication/stage4_revision'
old=ROOT/'results/replication/stage4'
reports=ROOT/'reports'
dread=lambda folder,name:rows(folder/f'{name}.tsv')
index=lambda records,key:{r[key]:r for r in records}

def md(name, content):
    (reports/name).write_text(content.strip()+'\n',encoding='utf8')

def docs():
    history=('univariate_Cox','multivariate_backward','model_metrics','time_AUC','PH_backward')
    if not all((old/f'{name}.tsv').is_file() for name in history):
        spark=dread(out,'Spark_consistency')[0]
        auc=dread(out,'all_AUC')
        md('第四阶段修正报告.md','\n'.join([
            '# 第四阶段修正运行','',
            '现代重算结果见 results/replication/stage4_revision。历史初版对照未提供。',
            f"5年 IPCW AUC 行数：{sum(r['method']=='IPCW' and r['day']=='1825' for r in auc)}",
            f"R 与 Spark 不匹配条数：{spark['mismatches']}",
        ]))
        return
    pre=index(dread(old,'univariate_Cox'),'symbol')
    post=index(dread(out,'univariate_Cox'),'symbol')
    prior=index(dread(old,'multivariate_backward'),'symbol')
    revised=index(dread(out,'multivariate_backward'),'symbol')
    spark=dread(out,'Spark_consistency')[0]
    assert set(pre)==set(post) and len(post)==202 and all(r['status']=='ok' for r in post.values())
    assert spark['mismatches']=='0' and spark['expression_genes']=='205'
    mapping=dread(out,'gene_mapping_revision')
    for r in mapping:
        r['revised_cox_status']=post.get(r['symbol'],{}).get('status','not_a_candidate')
    write(out/'gene_mapping_before_after.tsv',mapping,list(mapping[0]))
    coeff=[]
    for g in sorted(prior.keys()|revised.keys()):
        before=prior.get(g,{}).get('beta','')
        after=revised.get(g,{}).get('beta','')
        coeff.append(dict(gene=g,old_beta=before,new_beta=after,delta=float(after)-float(before) if before and after else '',
            status='retained' if before and after else 'added' if after else 'removed'))
    write(out/'model_coefficients_before_after.tsv',coeff,list(coeff[0]))
    before=index(dread(old,'model_metrics'),'model')
    after=index(dread(out,'model_metrics'),'model')
    n_pre=sum(r['status']=='ok' for r in pre.values())
    sel_pre=sum(r['selected']=='TRUE' for r in pre.values())
    sel_post=sum(r['selected']=='TRUE' for r in post.values())
    fdr=sum(float(r['BH'])<.05 for r in post.values())
    raw_auc=dread(out,'all_AUC')
    def km(folder,name):
        return {(r['model'],r['day']):r['auc'] for r in dread(folder,name) if r['method']=='KM'}
    a1=km(old,'time_AUC')
    a2=km(out,'all_AUC')
    ph1=index(dread(old,'PH_backward'),'term')['GLOBAL']['p']
    ph2=index(dread(out,'PH_backward'),'term')['GLOBAL']['p']
    diag=dread(out,'full_model_diagnostics')[0]
    comp=[('successful_univariate',n_pre,len(post)),('BH_number_of_tests',n_pre,len(post)),
          ('univariate_nominal',sel_pre,sel_post),('multivariable_n',len(prior),len(revised)),
          ('R7B_C_index',before['B']['c_index'],after['B']['c_index']),('R7B_global_PH_p',ph1,ph2)]
    comp += [(f'R7{m}_{day}d_KM_AUC',a1[m,day],a2[m,day]) for m in ('A','B') for day in ('365','1095','1825')]
    write(out/'replication_revision_delta.tsv',[dict(metric=m,original_stage4=b,revised_stage4=a) for m,b,a in comp],
          ['metric','original_stage4','revised_stage4'])
    external=json.loads((out/'GSE39582_expression_metadata.json').read_bytes())
    probes=dread(out,'GSE39582_probe_coverage')
    model_check=dread(out,'model_lock_roundtrip')
    assert max(float(r['max_roundtrip_error']) for r in model_check)<1e-9
    n_ipcw=[r for r in raw_auc if r['method']=='IPCW']
    assert len(n_ipcw)==6 and all(r['bootstrap_success']=='1000' for r in n_ipcw)
    curve = {}
    for r in dread(out,'all_ROC_coordinates'):
        curve.setdefault((r['model'],r['method'],r['day']),[]).append((float(r['FPR']),float(r['TPR'])))
    for r in raw_auc:
        pts=curve[(r['model'],r['method'],r['day'])]
        area=sum((x1-x0)*(y1+y0)/2 for (x0,y0),(x1,y1) in zip(pts,pts[1:]))
        if pts[-1][0]<pts[0][0]: area=-area
        assert abs(area-float(r['auc']))<1e-10,(r,area)
    print('All ROC curves independently reintegrated without modifying coordinates.')
    settings=out/'model_lock_v2.json'
    bind=json.loads(settings.read_bytes())
    bind['software'].update(PySpark=spark['spark'], Python=__import__('platform').python_version(),
                           NumPy=__import__('numpy').__version__)
    for n in ('B','B_both'):
        m=bind['models'][n]
        suffix='backward' if n=='B' else 'both'
        m['baseline']={'table':f'centered_baseline_{suffix}.tsv','centering':'coxph default, basehaz(centered=TRUE)',
            'reference':'model centered at covariates stored in coxph means; model formula and aliases in the companion dictionary',
            'model_object':f'data/derived/stage4_revision/model_{suffix}.rds (local)'}
    settings.write_text(json.dumps(bind,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    if (out/'figures').is_dir():
        for r in bind['models'].values():
            assert list(r['coefficients'])==r['gene_order']
    coxlines='\n'.join(f"| {m} | {b} | {a} |" for m,b,a in comp)
    auclines='\n'.join(f"| {r['model']} | {r['method']} | {r['day']} | {r['at_risk']} | {float(r['auc']):.5f} | "+
       (f"{float(r['lo']):.4f}–{float(r['hi']):.4f}" if r['lo']!='NA' else '—')+' |'
       for r in raw_auc if r['model'] in ('A','B'))
    md('第四阶段修正报告.md', f"""# 第四阶段修正报告

在阶段四的 590 名患者和 121 例死亡上重跑。候选集合固定为 202 个。优先匹配阶段二锁定的版本化 Ensembl 特征，固定模型中不属于交集的基因用阶段一唯一注释确定版本化特征。统一符号 C2ORF88 匹配 ENSG00000187699.10，原始符号 C2orf88。模型内部使用与基因一一对应的安全变量名，NKX2-3 因此可正常拟合。两基因单因素 P 分别为 {float(post['C2ORF88']['p']):.5f}、{float(post['NKX2-3']['p']):.5f}。R 与 Spark 共核查 205 个唯一特征。

## 修正前后

| 指标 | 补丁前 | 修正后 |
|---|---:|---:|
{coxlines}

BH 调整覆盖全部 {len(post)} 项实际检验，{fdr} 项达到 FDR < 0.05。名义 P < 0.05 用于主筛选。Backward 与双向 AIC 都保留 {len(revised)} 个基因。前后系数及变动记录见对照表。全模型每参数 {float(diag['events_per_parameter']):.2f} 个死亡事件，最终模型每参数 {121/len(revised):.1f} 个死亡事件。全局 PH 检验 P 为 {float(ph2):.6g}，提示比例风险假设不满足；保留预设搜索得到的模型。C-index 和 AUC 使用同队列评价，属于表观性能。

## 三种时间依赖 ROC

| 模型 | 方法 | 天 | 在险 | AUC | 95% CI |
|---|---|---:|---:|---:|---:|
{auclines}

IPCW 定义累计病例为预测日前或当天死亡者，动态对照为观察时间严格超过预测日者。用边际 Kaplan–Meier 将删失视为估计事件。病例权重为 G(T−) 的倒数，对照权重为 G(t) 的倒数；更早删失者不作观测对照。相同分数按半权处理。区间用 1,000 次患者重抽样，每次重新估计删失分布，R7B 区间以已拟合评分为条件。各时点的权重、删失生存概率和有效样本量单列。

KM 与 NNE 保留 survivalROC 原始坐标。KM 的部分点超界且存在回折，原始输出未排序或截断。IPCW 坐标全部在 0–1 容差内，两轴均单调。IPCW 已锁为后续时间依赖 AUC 的主方法，KM 和 NNE 为复现及敏感性对照。

## 锁定与复核

R7A 原系数不变。重新读取具名模型配置重算风险评分，与本轮模型分数最大绝对差为 {max(float(r['max_roundtrip_error']) for r in model_check):.3g}。R7A 与补丁前评分最大绝对差为 {float(model_check[0]['max_prepatch_A_error']):.3g}。R7B 拟合对象保留在本地，基线累计风险以模型中心点为参考，仅适用于本次表达尺度及 Cox 定义。

Spark 独立计算 590 名病例的 OS、表达和固定评分，超容限项 {spark['mismatches']} 条。最大表达差 {float(spark['max_expression_delta']):.3g}，最大风险评分差 {float(spark['max_score_delta']):.3g}，浮点容限 {spark['tolerance']}。患者级数据保留在本地。

[完整结果](../results/replication/stage4_revision/) · [原论文](https://doi.org/10.1016/j.gene.2019.01.001)
""")
    md('第四阶段修正比例风险检验报告.md',f"""# 第四阶段修正比例风险检验报告

Backward AIC 最终模型的 cox.zph 全局 P 为 {float(ph2):.8g}，补丁前为 {float(ph1):.8g}。按 Efron 处理结局时间并列，采用 cox.zph 默认 KM 时间变换。逐基因检验、相关矩阵和 dfbetas 汇总见结果表。全局结果提示至少部分系数可能随时间变化。风险评分继续用于原定的相对排序和描述性比较，恒定 HR 与基线累计风险不宜直接推广至不同人群和随访时段。未基于 PH 检验删减变量。""")
    md('第四阶段修正R与PySpark一致性报告.md',f"""# 第四阶段修正 R 与 PySpark 一致性报告

阶段二的版本化 Ensembl 字典提供共享输入。R 与 PySpark 独立选择计数行，使用同一锁定文库大小按各自实现计算 log2-CPM。Spark 独立关联临床字段、复核病例去重、长宽变换并重算固定评分。患者和结局要求精确一致，表达与风险评分容限为 {spark['tolerance']}。

有效患者 {spark['valid']} 名、特征 {spark['expression_genes']} 个，不一致记录 {spark['mismatches']} 条。最大表达差 {spark['max_expression_delta']}，最大评分差 {spark['max_score_delta']}。""")
    coverage={m:sum(int(r['covered']) for r in probes if r['model']==m) for m in ('A','B')}
    md('第五阶段预设方案与外部表达检查.md',f"""# 第五阶段预设方案与外部表达检查

GSE39582 Series Matrix 与 GPL570 注释均通过读取和完整性检查。矩阵 {external['matrix_rows']:,} 个探针、{external['expression_columns']} 列表达；注释版本 {external['platform']['version']}。表达文件处理记录为 RMA 和 ComBat。R7A 覆盖 {coverage['A']}/9 个基因，R7B 覆盖 {coverage['B']}/{len(revised)} 个基因。探针覆盖按在表达矩阵中存在且唯一映射到基因的规则核对。外部生存结局未解析或用于选择。

## 外部验证预设

严格验证须先证明芯片表达可映射到 TCGA 锁定的 log2-CPM 量纲。探针覆盖和同属对数尺度不足以证明量纲可比。有独立同一样本双平台桥接数据时，可预设唯一探针聚合规则，使用训练或桥接数据估计逐基因映射，并在任何外部结局解盲前锁定。只有在可比性有预设证据时才使用原系数及 TCGA 中位数。当前项目缺少这种桥接证据，严格固定尺度外部验证暂列不可评估。平台内按表达方向预设的标准分数或秩只能作为探索性表征；如重新估计系数，应命名为模型迁移或重新训练后验证。不得用外部结局选择探针、转换、基因或阈值。

主评价为 1825 天累计病例/动态对照 IPCW AUC，按验证队列仅估计边际删失分布并重抽患者评估区间。次要指标是 365、1095 天 IPCW AUC、Harrell C-index、分组 KM 和 log-rank。报告在险数、权重与结局支持不足情况；复现补充报告 KM 与 NNE。阈值只允许使用可比较尺度下已锁定的 TCGA 截点。若提供重训模型的绝对风险，须另验证经锁定基线函数得到的校准。

## PySpark 无监督聚类预设

仅在后续阶段实施。发现集限 TCGA 每人一份原发瘤，输入锁定共同 DEG 表达；在发现集固定无监督标准化、PCA 与 KMeans，种子 2019。探索 K = 2–6，按轮廓系数及重抽样稳定性择定，平分优先较小 K。生存结局在锁定聚类后才用于描述性比较，不据此选 K、主成分数或基因。任何跨平台应用先核实量纲，沿用发现集拟合的变换与中心。记录样本排除、缺失、模型配置和簇大小。
""")


if __name__ == "__main__":
    docs()
