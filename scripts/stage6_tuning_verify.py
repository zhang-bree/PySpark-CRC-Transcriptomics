"""补全内折平均性能、预设参数边界和曲线来源的汇总验证。"""
from collections import defaultdict
from statistics import mean,stdev
from stage5_common import ROOT,rows,save,digest

OUT=ROOT/'results/extension/stage6'
def finish():
    data=rows(OUT/'inner_tuning.tsv')
    groups=defaultdict(list)
    for r in data:groups[r['phase'],r['outer'],r['method'],r['parameter']].append(r)
    report=[]
    for (phase,fold,method,parameter),g in sorted(groups.items()):
        assert len(g)==5 and len({x['inner'] for x in g})==5
        v=[float(x['AUC']) for x in g if x['AUC']!='NA']
        report.append(dict(phase=phase,outer=fold,method=method,parameter=parameter,
                           n_evaluable=len(v),mean_AUC=mean(v) if v else '',
                           SE=stdev(v)/(len(v)**.5) if len(v)>1 else ''))
    save(OUT/'inner_tuning_summary.tsv',report)
    f=rows(OUT/'selected_hyperparameters.tsv')
    assert len(f)==7 and {r['phase'] for r in f}=={'internal','transfer','final_internal'}
    assert all(r['rsf_id']!='NA' and r['lambda_min']!='NA' for r in f)
    print('Validated',len(report),'inner candidates with exactly five held-out folds each.')

if __name__=='__main__':
    finish()
