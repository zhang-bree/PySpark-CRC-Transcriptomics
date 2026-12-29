"""核验预测冻结，之后才挂接外部 OS。由 SHA-256 绑定各阶段输入。"""
import json,math
from hashlib import sha256
from zipfile import ZipFile
from datetime import datetime,timezone
from stage5_common import ROOT, digest, rows, save

out=ROOT/'results/extension/stage6'
local=ROOT/'data/derived/stage6'
s5=ROOT/'results/extension/stage5'
l5=ROOT/'data/derived/stage5'

def verify():
    for name,h in json.loads((s5/'input_sha256.json').read_bytes()).items():
        assert digest(ROOT/name)==h,name
    files=[OUT for OUT in (out/'external_model_lock.json',out/'outer_performance.tsv',out/'selected_hyperparameters.tsv',
       out/'split_audit.tsv',out/'inner_tuning.tsv',out/'selected_coefficients.tsv',out/'internal_ROC_coordinates.tsv',out/'external_new_model_cutoffs.tsv',local/'external_predictions_frozen.tsv',
       local/'final_TCGA.rds',local/'final_transfer.rds',s5/'H1_transfer_model_lock.json',l5/'GSE39582_frozen_scores.tsv',
       ROOT/'scripts/stage6_plan.json',ROOT/'data/derived/stage4_revision/R_OS_expression.tsv')]
    files += sorted((local).glob('outer_*.rds'))
    files += sorted(local.glob('CV_*.tsv'))
    files += sorted(local.glob('prediction_internal_*.tsv'))
    frozen={p.relative_to(ROOT).as_posix():digest(p) for p in files}
    old=json.loads((s5/'H1_outcome_access_gate.json').read_text(encoding='utf8'))
    assert digest(s5/'H1_transfer_model_lock.json')==old['model_sha256']
    assert digest(l5/'GSE39582_frozen_scores.tsv')==old['score_sha256']
    cfg=json.loads((out/'external_model_lock.json').read_bytes())
    pred=rows(local/'external_predictions_frozen.tsv')
    original={r['patient_id']:r for r in rows(l5/'GSE39582_frozen_scores.tsv')}
    assert len(pred)==len(original)==566 and {r['patient_id'] for r in pred}==set(original)
    for r in pred:
        prior=original[r['patient_id']]
        for model in ('T-A','T-B'):
            assert abs(float(r[model])-float(prior[model]))<1e-10
            assert r[model+'_group']==prior[model+'_group']
    fileset=sorted(local.glob('prediction_internal_*_M4.tsv'))
    assert len(fileset)==5
    rsf=[]
    for p in fileset:
        for r in rows(p):
            f=dict(patient_id=r['patient_id'],fold=r['fold'])
            for day in (365,1095,1825):
                v=float(r[f'risk_{day}'])
                assert 0<=v<=1
                f[f'survival_{day}']=1-v
            assert f['survival_365']+1e-12>=f['survival_1095'] and f['survival_1095']+1e-12>=f['survival_1825']
            rsf.append(f)
    assert len(rsf)==len({r['patient_id'] for r in rsf})==590
    save(local/'RSF_out_of_fold_survival.tsv',rsf)
    ext=[]
    for r in pred:
        f=dict(patient_id=r['patient_id'])
        for day in (365,1095,1825):
            risk=float(r[f'M4_{day}'])
            assert 0<=risk<=1
            f[f'survival_{day}']=1-risk
        ext.append(f)
    save(local/'RSF_external_survival.tsv',ext)
    for name in ('RSF_out_of_fold_survival.tsv','RSF_external_survival.tsv'):
        frozen[f'data/derived/stage6/{name}']=digest(local/name)
    assert cfg['outcomes_opened'] is False
    assert {'M1','M2','M3','M4'}<=set(cfg['model_rules'])
    frozen['results/extension/stage6/external_OS_evidence.json']=digest(out/'external_OS_evidence.json')
    content=dict(utc=datetime.now(timezone.utc).isoformat(),state='all TCGA models and all external predictions locked before clinical join',
           evaluation_status='exploratory published GEO OS; provider time origin remains unconfirmed',sha256=frozen)
    (out/'external_outcome_release_gate.json').write_text(json.dumps(content,indent=2),encoding='utf8')
    return content

def run():
    gate=verify()
    evidence=json.loads((out/'external_OS_evidence.json').read_bytes())
    assert evidence['event_verified_for_exploratory_use'] is True
    p=rows(local/'external_predictions_frozen.tsv')
    t=rows(l5/'GSE39582_clinical.tsv')
    c={a['patient_id']:a for a in t}
    a={r['patient_id']:r for r in rows(local/'GSE39582_adapted_labels_aligned.tsv')}
    assert len(p)==len(c)==len(a)==len({v['patient_id'] for v in p})==566
    outcomes=[]
    for r in p:
        key=r['patient_id']
        original=c[key]
        raw=original['OS_source_months']
        e=original['OS_source_event']
        x=float(raw) if raw else math.nan
        valid=math.isfinite(x) and x>0 and e in {'0','1'}
        outcomes.append(dict(patient_id=key,raw_months=raw,raw_event=e,OS_time=x*30.4375 if valid else None,
           OS_event=e if valid else None,cluster=a[key]['cluster'],valid=int(valid)))
    save(local/'external_OS_exploratory.tsv',outcomes)
    n=sum(r['valid'] for r in outcomes)
    assert n==556
    save(out/'external_OS_flow.tsv',[dict(tumor=len(p),valid=n,
       deaths=sum(r['OS_event']=='1' for r in outcomes),censored=sum(r['OS_event']=='0' for r in outcomes),
       nonpositive=sum(r['raw_months']!='' and float(r['raw_months'])<=0 for r in outcomes),
       missing=sum(not r['raw_months'] or r['raw_event'] not in {'0','1'} for r in outcomes))])
    assert all(digest(ROOT/k)==v for k,v in gate['sha256'].items())
    print('External OS joined after',len(gate['sha256']),'freeze assertions;',n,'eligible')

if __name__=='__main__':
    run()

