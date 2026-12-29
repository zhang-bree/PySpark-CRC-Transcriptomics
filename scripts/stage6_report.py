"""汇总配对内部折、外部探索性结果及论文证据，保留原始计算表。"""
import math,statistics,json
from collections import defaultdict,Counter
from hashlib import sha256
from io import BytesIO
from zipfile import ZipFile,ZIP_DEFLATED
from xml.etree import ElementTree as ET
import numpy as np
from pypdf import PdfReader
from stage5_common import ROOT,GENES,rows,save,digest

OUT=ROOT/'results/extension/stage6'
LOCAL=ROOT/'data/derived/stage6'
REPO=ROOT/'reports'
def rd(n): return rows(OUT/(n+'.tsv'))
def js(n): return json.loads((OUT/(n+'.json')).read_bytes())
def val(x):
    try:
        y=float(x)
        return y if math.isfinite(y) else None
    except (ValueError,TypeError): return None
def fmt(x,n=3):
    f=val(x)
    return f'{f:.{n}f}' if f is not None else 'NA'
def md(n,s): (REPO/n).write_text(s.strip()+'\n',encoding='utf8')

def summarize():
    performance=rd('outer_performance')
    groups=defaultdict(list)
    for r in performance:groups[r['model'],r['day']].append(r)
    assert performance and set(r['model'] for r in performance)=={'M0','M1','M2','M3','M3_1se','M4','R7A_historical'}
    stats=[]
    for (m,day),g in sorted(groups.items()):
        assert len(g)==5 and len({r['fold'] for r in g})==5
        a=[x for r in g if (x:=val(r['AUC'])) is not None]
        c=[x for r in g if (x:=val(r['C_index'])) is not None]
        stats.append(dict(model=m,day=day,n_folds_AUC=len(a),mean_auc=statistics.mean(a) if a else '',
           sd_auc=statistics.stdev(a) if len(a)>1 else '',n_folds_C=len(c),mean_C=statistics.mean(c) if c else '',
           sd_C=statistics.stdev(c) if len(c)>1 else ''))
    save(OUT/'internal_summary.tsv',stats)
    ref={(r['fold'],r['day'],r['model']):r for r in performance}
    pairs=[]
    for r in performance:
        if r['model'] not in ('M3','M3_1se','M4'):continue
        for baseline in ('M0','M1','M2'):
            b=ref[r['fold'],r['day'],baseline]
            assert r['n']==b['n'] and r['events']==b['events']
            values=[val(v) for v in (r['AUC'],b['AUC'],r['C_index'],b['C_index'])]
            da=values[0]-values[1] if None not in values[:2] else ''
            dc=values[2]-values[3] if None not in values[2:] else ''
            pairs.append(dict(fold=r['fold'],day=r['day'],model=r['model'],baseline=baseline,
                delta_AUC=da,delta_C_index=dc,common_test_n=r['n']))
    save(OUT/'paired_outer_fold_differences.tsv',pairs)
    sel=rd('selected_coefficients')
    freqs=Counter((r['model'],r['gene']) for r in sel if r['phase']=='internal' and r['model'] in ('M2','M3','M3_1se'))
    forest={}
    for k in range(1,6):
        p=OUT/f'RSF_importance_internal_{k}.tsv'
        if p.exists():forest[k]={r['gene']:float(r['importance']) for r in rows(p)}
    ranked={k:sorted(v,key=v.get,reverse=True) for k,v in forest.items()}
    stability=[]
    for k,a in forest.items():
        for j,b in forest.items():
            if j>k:
                common=sorted(a.keys()&b.keys())
                ranka={g:i for i,g in enumerate(ranked[k])};rankb={g:i for i,g in enumerate(ranked[j])}
                stability.append(dict(fold1=k,fold2=j,n=len(common),
                   Spearman=float(np.corrcoef([ranka[g] for g in common],[rankb[g] for g in common])[0,1]),
                   top20_Jaccard=len(set(ranked[k][:20])&set(ranked[j][:20]))/len(set(ranked[k][:20])|set(ranked[j][:20]))))
    save(OUT/'RSF_importance_stability.tsv',stability)
    save(OUT/'internal_feature_frequency.tsv',[dict(gene=g,M2_folds=freqs['M2',g],M3_folds=freqs['M3',g],
         M3_1se_folds=freqs['M3_1se',g],RSF_top20_folds=sum(g in a[:20] for a in ranked.values()),
         RSF_mean_importance=statistics.mean([a[g] for a in forest.values()]) if forest else '') for g in GENES])
    flow=rd('external_OS_flow')[0]
    batch=js('batch_lock')
    assert not batch['os_used']
    gate=js('external_outcome_release_gate')
    for p,h in gate['sha256'].items():assert digest(ROOT/p)==h,p
    external=rd('external_IPCW_AUC')
    co={r['model']:r for r in rd('external_C_index')}
    ranks=rd('external_logrank')
    table_int='\n'.join(f"| {r['model']} | {r['n_folds_AUC']} | {fmt(r['mean_auc'])} | {fmt(r['sd_auc'])} | {fmt(r['mean_C'])} | {fmt(r['sd_C'])} |"
                       for r in stats if r['day']=='1825')
    at_fold=[int(r['at_risk']) for r in performance if r['model']=='M0' and r['day']=='1825']
    table_ext='\n'.join(f"| {r['model']} | {fmt(r['auc'])} | {fmt(r['lo'])}–{fmt(r['hi'])} | {fmt(co[r['model']]['C_index'])} |"
                       for r in external if r['day']=='1825')
    kk=next(r for r in ranks if r['model']=='H2_external')
    tech={(r['branch'],r['field']):r for r in rd('batch_clinical_associations')}
    log={r['branch']:r for r in rd('batch_OS_logrank')}
    audit=rd('split_audit')
    assert all(r['overlap']=='0' for r in audit)
    assert len([r for r in audit if r['phase']=='internal'])==30
    assert sum(int(r['test_n']) for r in audit if r['phase']=='internal' and r['inner']=='0')==590
    assert sum(int(r['test_events']) for r in audit if r['phase']=='internal' and r['inner']=='0')==121
    for name,coord,result,fcol,acol in [
      ('external','external_ROC_coordinates','external_IPCW_AUC',None,'auc'),
      ('internal','internal_ROC_coordinates','outer_performance','fold','AUC')]:
        key=lambda r:(r['model'],r['day'],r[fcol] if fcol else '')
        vals=defaultdict(list)
        for r in rd(coord): vals[key(r)].append((float(r['FPR']),float(r['TPR'])))
        for r in rd(result):
            aa=val(r[acol]); pts=vals.get(key(r))
            if aa is None:continue
            assert pts and abs(sum((x1-x0)*(y1+y0)/2 for (x0,y0),(x1,y1) in zip(pts,pts[1:]))-aa)<1e-10
    evidence=js('external_OS_evidence')
    assoc_lines='\n'.join(f"| {v} | {fmt(tech['original',v]['effect'])} | {fmt(tech['adjusted',v]['effect'])} | {tech['adjusted',v]['BH']} |"
                          for v in ('plate','center','project','stage'))
    measures={(r['model'],r['day']):r for r in stats}
    good=lambda m:val(measures[m,'1825']['mean_auc'])
    clinical=good('M0')
    gene=good('M1')
    model_better=[g for g in ('M3','M4') if good(g) is not None and gene is not None and good(g)>gene]
    conclusion=('部分支持' if model_better else '未得到支持')
    qs=[r for r in external if r['day']=='1825' and r['model'] in ('T-A','T-B','M2','M3','M4')]
    r5={r['model']:r for r in qs}
    extcomp=(f"LASSO、RSF 的探索性 5 年 AUC 分别为 {fmt(r5.get('M3',{}).get('auc'))}、{fmt(r5.get('M4',{}).get('auc'))}，"
              f"T-A、T-B 分别为 {fmt(r5.get('T-A',{}).get('auc'))}、{fmt(r5.get('T-B',{}).get('auc'))}。")
    reasons=[
      dict(hypothesis="H1",judgment="部分支持",evidence="跨平台重新拟合与评分可执行；外部探索性评价已完成",limitation="时间起点只有二次证据，严格同定义验证不可评价"),
      dict(hypothesis="H2",judgment="部分支持",evidence=f"原 K3 重抽样 ARI 0.938；秩适配 ARI 0.836；板号校正 ARI {batch['ARI']:.3f}",limitation="技术影响明显；原分型未经独立严格同尺度验证"),
      dict(hypothesis="H3",judgment=conclusion,evidence=f"内层仅用 TCGA 调参；与九基因重拟合相比，平均 5 年 AUC 更高的 ML 方案为 {', '.join(model_better) or '无'}",limitation="探索性外部端点；五折配对描述不支持统计学显著优越性")]
    save(OUT/'innovation_evidence.tsv',reasons)
    md('第六阶段最终证据报告.md',f"""
# 第六阶段最终证据报告

## H1 外部 OS 补充评价

GSE39582 的 566 份肿瘤中，{flow['valid']} 份发布 OS 记录有正时间和有效事件编码，其中死亡 {flow['deaths']}、删失 {flow['censored']}。0 为删失、1 为死亡。原始月数乘 30.4375 换算为天，排除 {flow['nonpositive']} 条非正时间和 {flow['missing']} 条缺失记录，无插补。发布者原论文明确的是从手术到复发的 RFS；GEO 未明确绑定 OS 起点。GDI1 二次研究的 Figure 4 对 GSE39582 OS 使用术后月份。Barras 原文可核实其分析 GSE39582 OS，补充方法访问状况见证据说明。TCGA 的诊断起点和外部可能的手术起点存在定义差别。以下结果仅为探索性评价。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) · [Marisa 原文](https://doi.org/10.1371/journal.pmed.1001453) · [Barras](https://doi.org/10.1158/1078-0432.CCR-16-0140) · [GDI1 Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8806759/pdf/#page=8)

| 模型 | 5 年 IPCW AUC | 95% CI | Harrell C-index |
|---|---:|---:|---:|
{table_ext}

T-A 和 T-B 延用第五阶段原已冻结系数、分数及阈值。M1 秩适配与 T-A 使用同一基因、同一训练数据和等价的线性表征，预测排序与外部 AUC 一致，不能当作独立重复证据。其它模型在 TCGA 用秩表征重新拟合，外部仅用事先指定的队列内无标签秩适配。1,000 次患者 bootstrap 每次重新估计删失分布，区间以已完成的秩转换和评分为条件。各时点在险人数、有效样本量、权重、ROC 坐标和 KM 在险表单独保存。连续风险 HR 按各模型自身的一单位风险报告，RSF 的单位为 1095 天死亡风险从 0 到 1 的全尺度，HR 数值不宜在模型之间直接比较。无可比原尺度桥接证据，严格原系数外部验证仍不可评价。映射后的外部亚型全局 log-rank P 为 {float(kk['logrank']):.5g}。

## H2 分型及板号敏感性

以样本来源中心、板号和测序中心为不同字段。测序中心只有一个观察水平。板号中有 {batch['supported_plates']} 个组达到至少 10 人，{batch['pool_n']} 人进入小组汇总。联合线性模型保留年龄、分期、性别和 COAD/READ 项，仅减去板号拟合效应。设计满秩 {batch['full_rank']}/{batch['columns']}，剩余自由度 {batch['residual_df']}。总表达方差保留 {batch['variance_ratio']:.2%}。拟合不读取 OS，PySpark 重新标准化、PCA 并固定 K=3。校正前后 ARI 为 {batch['ARI']:.4f}，轮廓系数从 0.260 变为 {batch['silhouette']:.3f}。原分型维持主分析；校正后的标签对板号处理明显敏感。

| 字段 | 原分型效应量 | 校正后效应量 | 校正后 BH P |
|---|---:|---:|---:|
{assoc_lines}

OS 在分型锁定后挂接。全局 Log-rank P 从 {float(log['original']['logrank']):.5g} 变为 {float(log['adjusted']['logrank']):.5g}，仅作敏感性描述。主分型与秩适配分型的标签通过 TCGA 列联表的一一最大重合映射对齐；对应表和批次校正后标签映射均保存。

## H3 嵌套交叉验证

590 名患者、121 例死亡。统一按事件分层 5 外折、5 内折。M0 使用年龄和 AJCC 分期，在训练折内补年龄中位数，并保留未知分期，所有模型使用同一测试人群。M1 在训练折拟合固定九基因集合。M2 在各训练折重筛单因素 P < 0.05 的基因并进行 backward AIC。M3 用 glmnet Cox LASSO 和明确的 Breslow 并列规则，主方案选内折平均 3 年 IPCW AUC 最佳的 lambda，并列时取更大 lambda；1-SE 为敏感性。M4 用 ranger 右删失 log-rank 森林，同一 3 年 IPCW 指标选 mtry 和叶节点样本数，训练为 500 棵树。模型内的 Cox 风险方向为高分高风险，RSF 用各时点 1-S(t)，C-index 用固定 1095 天风险。

锁定的上游 log2-CPM 和候选集合是本次模型比较的输入。各折分别学习缺失值填补、特征中心及标准差；外部迁移版调参中的秩参照也只从内训练折估计。由于九基因来自历史 TCGA，202 个候选 DEG 也使用过全 TCGA 的肿瘤/正常表型，内部结论以既有候选及表达测量为条件。R7A 历史固定评分单列，不参与模型优劣推断。未生成未经基线校准的绝对生存概率或 Brier 分数。

| 模型 | 有效折数 | 5 年 AUC 均值 | SD | C-index 均值 | SD |
|---|---:|---:|---:|---:|---:|
{table_int}

{extcomp}点估计和逐折差异用于描述，五折之间具有训练样本重叠，不能据此宣称统计学优势。五个测试折在第 1825 天的在险人数为 {", ".join(str(n) for n in at_fold)}，少量动态对照和较高 IPCW 权重限制了折间稳定性。初次运行的 glmnet 接口警告和 step 数据作用域错误在正式重跑前修正；保留尝试日志。正式运行按预设允许的规模将调参与最终森林统一为 500 棵以控制计算耗时。外部结果未参与更改规则。森林 OOB 曲线用同一超参数和种子重拟合不同树数获得。完整模型、分折预测、患者标识及原始临床留在项目本地。

## 创新假设判定

| 假设 | 判定 | 理由 |
|---|---|---|
| H1 跨平台迁移 | 部分支持 | 目标数据可评分，已得到探索性表现，严格同定义验证仍不可评价。 |
| H2 PySpark 分型 | 部分支持 | 原分型可重复，但板号敏感性大，不能把所有差异解释为生物亚型。 |
| H3 生存机器学习 | {conclusion} | 同折点估计比较已完成，领先不等同于统计学优越，外部结局为探索性。 |
""")
    md('第六阶段外部OS证据审核.md',f"""
# 外部 OS 证据与分析边界

**原始发布**：GEO 分列 os.delay (months)、os.event、rfs.delay、rfs.event。Marisa 等明确从手术起算的终点是 RFS，不能把这条定义直接转到 OS。[GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) · [Marisa](https://doi.org/10.1371/journal.pmed.1001453)

**二次研究**：Barras 的生存结果明确分别列出 OS 与 RFS，包含 GSE39582。{evidence['barras_supplement_status']} [Barras](https://doi.org/10.1158/1078-0432.CCR-16-0140)

**二次研究**：GDI1 Figure 4 将 GSE39582 III 期病例的 OS 横轴标为术后月份，提供手术起点的直接图示，但不是数据提供者对全队列字典的声明。[Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8806759/pdf/#page=8)

**执行判断**：数据库明确发布独立的 OS 时间和事件，采用公布的 0/1 编码。时间单位明确，起点绑定尚缺提供者的直接确认。使用实际 OS 字段开展探索性分析，不重编码为 RFS/DFS 或推算确切诊断日与手术日间隔。不构成严格同定义外部验证。
""")
    md('第六阶段批次敏感性报告.md',f"""
# 第六阶段批次敏感性报告

结果源于无结局的联合残差化。TCGA 条码的 TSS 表示样本来源，plate 与 aliquot 板号对应，测序中心这一列恒定。板号小组池化后模型设计满秩，并保留 COAD/READ、年龄、性别和阶段。原始技术字段的 Cramér V、交叉空单元比例及校正前后关联检验均保留；联合模型的可识别性并不排除技术批次和生物学部分混杂。

校正前后 ARI={batch['ARI']:.5f}，校正后轮廓系数 {batch['silhouette']:.5f}，提示对板号处理敏感。原方案不替换。两种分型锁定后才进行生存关联，P 值不用于选择参数。外部适配标签的一一映射基于 TCGA 对应列联表。
""")
    md('第六阶段泄漏与重跑核查.md',f"""
# 第六阶段泄漏核查

固定划分按事件分层。5 个外测试折合计 590 名患者和 121 例死亡。分折缺失处理、标准化、筛选、LASSO/RSF 调参均发生于训练侧，固定输入和候选集的上游边界见主报告。临床模型同样使用全部患者。RSF 没有将死亡与存活转为二分类。

完成五折性能、最终 TCGA 拟合与跨平台再拟合后，冻结所有模型、分折和外部预测。复核历史审核包的既有 SHA-256 或 ZIP 整体 CRC，以及第五阶段锁定输入哈希，复核原 T-A/T-B 预测指纹，然后才关联外部 OS。冻结日志绑定 {len(gate['sha256'])} 项。审核前再次逐项校验，ROC 坐标按原顺序重积分与 AUC 一致。

原患者身份、分折分配、风险值和 RDS 保存在项目本地。压缩包保留聚合与曲线坐标。外部预测的所有系数和阈值在关联外部 OS 前冻结，后续没有依其表现重新拟合。
""")
    tex=[r'\begin{tabular}{lrrrr}',r'\toprule',r'Model & AUC & AUC SD & C-index & C-index SD \\',r'\midrule']
    for r in stats:
        if r['day']=='1825':
            tex.append(r['model'].replace('_','-')+' & '+' & '.join(fmt(r[k]) for k in ('mean_auc','sd_auc','mean_C','sd_C'))+r' \\')
    tex += [r'\bottomrule',r'\end{tabular}']
    tex += ['',r'\begin{tabular}{lrrrr}',r'\toprule',r'Model & AUC & Lower 95\% & Upper 95\% & C-index \\',r'\midrule']
    for r in external:
        if r['day']=='1825':
            tex.append(' & '.join([r['model'].replace('_','-'),fmt(r['auc']),fmt(r['lo']),fmt(r['hi']),fmt(co[r['model']]['C_index'])])+r' \\')
    tex += [r'\bottomrule',r'\end{tabular}']
    (OUT/'paper_three_line_tables.tex').write_text('\n'.join(tex)+'\n',encoding='utf8')
    print('Summary, folds, paired contrasts, and ROC reintegration verified.')


if __name__ == "__main__":
    summarize()
